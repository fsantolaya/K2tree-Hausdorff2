#!/usr/bin/env python3
"""
Test de Hausdorff con máscaras reales (.pt) para:
- Calcular k2t_maxheap_v2 y kamata por par de máscaras
- Comparar si dan el mismo resultado (tolerancia configurable)
- Detectar cuál algoritmo falla (segfault/timeout) y en qué par exacto
- REPORTAR TODOS LOS FALLOS con detalles completos
- Exportar fallos a CSV (opcional)
 - Ahora incluye también el algoritmo 'taha'

Cada cálculo se aísla en un subproceso para poder capturar segfaults sin
caer el proceso principal. Si un subproceso sale con código 139 o -11 => segfault.

Uso rápido:
  python test_hausdorff.py \
    --dataset-dir Dataset/dataset_2_norm_sin_aug/mascaras \
    --max-pairs 1000 --timeout 5 --tolerance 1e-6 \
    --export-failures failures.csv

"""

import argparse
import csv
import os
import tempfile
import sys
import time
import math
import traceback
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import List, Tuple, Optional, Dict, Any

import numpy as np
import torch
from tqdm import tqdm
import multiprocessing as mp

# Asegurar que se pueda importar el módulo local
REPO_ROOT = Path(__file__).parent.resolve()
sys.path.insert(0, str(REPO_ROOT))

from hausdorff_k2tree.pytorch_utils import HausdorffMetric


@dataclass
class Pair:
    pred_path: Path
    target_path: Path


@dataclass
class FailureRecord:
    """Registro detallado de un fallo"""
    pair_index: int
    pred_path: str
    target_path: str
    algorithm: str  # 'k2t_maxheap_v2', 'kamata', 'taha'
    error_type: str  # 'crash', 'timeout', 'error', 'teardown_error'
    exitcode: Optional[int]
    error_msg: Optional[str]
    time_elapsed: float
    stderr_output: Optional[str]  # Captura de stderr del proceso C++
    # Datos del otro algoritmo (si funcionó)
    other_algo_ok: bool
    other_algo_distance: Optional[float]
    other_algo_time: Optional[float]


def find_mask_pairs(dataset_dir: Path, max_pairs: int, per_patient_limit: Optional[int], shuffle: bool) -> List[Pair]:
    """Genera pares de máscaras .pt recorriendo subcarpetas (pacientes).
    Forma pares adyacentes dentro del mismo paciente: (0,1), (2,3), ...
    """
    all_pairs: List[Pair] = []
    patient_dirs = sorted([d for d in dataset_dir.iterdir() if d.is_dir()])

    rng = np.random.default_rng(42)
    if shuffle:
        rng.shuffle(patient_dirs)

    for pdir in patient_dirs:
        pt_files = sorted(list(pdir.glob('*.pt')))
        if per_patient_limit is not None:
            pt_files = pt_files[:max(0, per_patient_limit)]
        # Crear pares adyacentes
        for i in range(0, len(pt_files) - 1, 2):
            all_pairs.append(Pair(pred_path=pt_files[i], target_path=pt_files[i+1]))
            if len(all_pairs) >= max_pairs:
                return all_pairs
    return all_pairs


def _compute_distance_worker(algo: str, pred_path: str, target_path: str, max_level: int, lambda_param: int, stderr_path: str, q: mp.Queue):
    """Worker aislado en subproceso que calcula una distancia.
    Envía de vuelta un dict con 'ok', 'distance', 'time', 'error'.
    Redirige el stderr de C/C++ (fd=2) a un archivo temporal provisto por el padre.
    """
    import sys
    import os

    # Redirigir fd 2 (stderr) a archivo para capturar mensajes nativos
    try:
        fd = os.open(stderr_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        os.dup2(fd, 2)
        os.close(fd)
    except Exception:
        # Si falla la redirección, continuamos; no capturaremos stderr nativo
        pass

    start = time.time()

    try:
        # Cargar máscaras
        pred = torch.load(pred_path)
        target = torch.load(target_path)

        if isinstance(pred, torch.Tensor):
            pred = pred.cpu().numpy()
        if isinstance(target, torch.Tensor):
            target = target.cpu().numpy()

        # Asegurar 2D y binarizar (umbral 0.5)
        pred = np.squeeze(pred)
        target = np.squeeze(target)
        pred = (pred > 0.5).astype(np.uint8)
        target = (target > 0.5).astype(np.uint8)

        # Crear métrica y calcular
        metric = HausdorffMetric(algorithm=algo, max_level=max_level, lambda_param=lambda_param)
        # Usamos la ruta "privada" que opera sobre np arrays ya binarizados
        dist = metric._calculate_single(pred, target)
        elapsed = time.time() - start

        q.put({"ok": True, "distance": float(dist), "time": elapsed, "error": None})
    except Exception as e:
        elapsed = time.time() - start
        error_detail = f"{type(e).__name__}: {e}\n{traceback.format_exc()}"
        q.put({"ok": False, "distance": None, "time": elapsed, "error": error_detail})


def compute_distance_isolated(algo: str, pred_path: Path, target_path: Path, *, max_level: int, lambda_param: int, timeout: float) -> Dict[str, Any]:
    """Ejecuta el cálculo en un subproceso para capturar segfaults/timeouts.
    Retorna dict con:
      - ok (bool)
      - distance (float|None)
      - time (float)
      - crashed (bool) -> True si exitcode 139 o -11
      - timeout (bool)
      - error (str|None)
      - stderr (str|None) -> Salida de stderr del C++
      - exitcode (int|None)
    """
    ctx = mp.get_context('spawn')
    q: mp.Queue = ctx.Queue()
    # Crear archivo temporal para capturar stderr nativo del hijo
    fd_tmp, stderr_path = tempfile.mkstemp(prefix=f"hd_{algo}_", suffix=".stderr")
    os.close(fd_tmp)
    p = ctx.Process(target=_compute_distance_worker, args=(algo, str(pred_path), str(target_path), max_level, lambda_param, stderr_path, q))
    start = time.time()
    p.start()
    p.join(timeout)

    result: Dict[str, Any]
    crashed = False
    timed_out = False
    stderr_output = None

    if p.is_alive():
        # Timeout: matar child
        p.terminate()
        p.join(1)
        timed_out = True
        result = {"ok": False, "distance": None, "time": time.time() - start, "error": f"timeout>{timeout}s", "exitcode": None}
    else:
        exitcode = p.exitcode
        if exitcode is None:
            # No debería pasar, pero por si acaso
            result = {"ok": False, "distance": None, "time": time.time() - start, "error": "unknown-exit", "exitcode": exitcode, "stderr": None}
        elif exitcode == 0:
            # Child ok, leer del queue
            try:
                result = q.get_nowait()
                # Detectar errores críticos en stderr aunque exitcode=0 (se leerá abajo del archivo)
                stderr_content = ''
                has_critical_error = any(pattern in stderr_content for pattern in [
                    'INTERNAL ASSERT FAILED',
                    'Segmentation fault',
                    'double free or corruption',
                    'malloc(): memory corruption',
                    'free(): invalid pointer',
                    'corrupted size vs. prev_size',
                    'Aborted',
                    'terminate called',
                ])
                
                if has_critical_error:
                    # Marcar como fallo aunque el cálculo fue exitoso
                    result['ok'] = False
                    result['error'] = 'Critical error in stderr (teardown/cleanup phase)'
                    result['exitcode'] = 0
                    result['teardown_error'] = True  # Flag especial
                    
            except Exception as e:
                result = {"ok": False, "distance": None, "time": time.time() - start, "error": f"no-result: {e}", "exitcode": exitcode, "stderr": None}
        else:
            # Crash: exitcode 139 (SIGSEGV) o -11 (también SIGSEGV)
            crashed = (exitcode in [139, -11])
            
            # Construir mensaje de error detallado
            signal_name = "SIGSEGV (Segmentation Fault)" if crashed else f"Signal {abs(exitcode) if exitcode < 0 else exitcode}"
            error_detail = f"child-exitcode={exitcode} ({signal_name})"
            
            result = {"ok": False, "distance": None, "time": time.time() - start, "error": error_detail, "exitcode": exitcode}

    # Leer stderr capturado desde el archivo temporal (si existe)
    stderr_text = None
    try:
        with open(stderr_path, 'r', encoding='utf-8', errors='replace') as fh:
            stderr_text = fh.read()
    except Exception:
        stderr_text = None
    finally:
        try:
            os.unlink(stderr_path)
        except Exception:
            pass

    # Adjuntar stderr al resultado y detectar errores críticos si no se hizo antes
    result['stderr'] = stderr_text
    if result.get('exitcode', 0) == 0 and result.get('ok', True):
        content = stderr_text or ''
        if any(pat in content for pat in [
            'INTERNAL ASSERT FAILED', 'Segmentation fault', 'double free or corruption',
            'malloc(): memory corruption', 'free(): invalid pointer', 'corrupted size vs. prev_size',
            'Aborted', 'terminate called']):
            result['ok'] = False
            result['error'] = 'Critical error in stderr (teardown/cleanup phase)'
            result['exitcode'] = 0
            result['teardown_error'] = True

    result["crashed"] = crashed
    result["timeout"] = timed_out
    result["algo"] = algo
    return result


def compare_algorithms_on_pairs(pairs: List[Pair], *, timeout: float, tolerance: float, max_level: int, lambda_param: int) -> Dict[str, Any]:
    """Procesa pares secuencialmente. Para cada par calcula k2t_v2 y kamata
    y también 'taha' en subprocesos aislados. Compara resultados y registra TODOS los fallos.
    """
    summary = {
        'total_pairs': len(pairs),
        'k2t_ok': 0,
        'k2t_fail': 0,
        'k2t_crash': 0,
        'k2t_timeout': 0,
        'kamata_ok': 0,
        'kamata_fail': 0,
        'kamata_crash': 0,
        'kamata_timeout': 0,
        'taha_ok': 0,
        'taha_fail': 0,
        'taha_crash': 0,
        'taha_timeout': 0,
        'both_ok_equal': 0,
        'both_ok_diff': 0,
        # Para pares cuando los 3 algoritmos están OK
        'all_three_equal': 0,
        'all_three_diff': 0,
        # Lista de FailureRecord para todos los fallos
        'failures': [],
        # Diferencias por pares cuando ambos están OK (para diagnósticos)
        'differences_k2t_kamata': [],
        'differences_k2t_taha': [],
        'differences_kamata_taha': [],
    }

    pbar = tqdm(enumerate(pairs), total=len(pairs), desc='Comparando pares')
    for idx, pair in pbar:
        # K2T v2
        r_k2t = compute_distance_isolated('k2t_maxheap_v2', pair.pred_path, pair.target_path,
                                          max_level=max_level, lambda_param=lambda_param, timeout=timeout)
        if r_k2t['ok']:
            summary['k2t_ok'] += 1
        else:
            summary['k2t_fail'] += 1
            if r_k2t['crashed']:
                summary['k2t_crash'] += 1
            if r_k2t['timeout']:
                summary['k2t_timeout'] += 1

        # Kamata
        r_kam = compute_distance_isolated('kamata', pair.pred_path, pair.target_path,
                                          max_level=max_level, lambda_param=lambda_param, timeout=timeout)
        if r_kam['ok']:
            summary['kamata_ok'] += 1
        else:
            summary['kamata_fail'] += 1
            if r_kam['crashed']:
                summary['kamata_crash'] += 1
            if r_kam['timeout']:
                summary['kamata_timeout'] += 1

        # Taha
        r_taha = compute_distance_isolated('taha', pair.pred_path, pair.target_path,
                                           max_level=max_level, lambda_param=lambda_param, timeout=timeout)
        if r_taha['ok']:
            summary['taha_ok'] += 1
        else:
            summary['taha_fail'] += 1
            if r_taha['crashed']:
                summary['taha_crash'] += 1
            if r_taha['timeout']:
                summary['taha_timeout'] += 1

        # Registro de TODOS los fallos detallados
        if not r_k2t['ok']:
            # K2T falló - crear registro de fallo
            is_teardown = r_k2t.get('teardown_error', False)
            error_type = "teardown_error" if is_teardown else ("timeout" if r_k2t['timeout'] else ("crash" if r_k2t['crashed'] else "error"))
            failure = FailureRecord(
                pair_index=idx,
                pred_path=str(pair.pred_path),
                target_path=str(pair.target_path),
                algorithm="k2t_maxheap_v2",
                error_type=error_type,
                exitcode=r_k2t.get('exitcode', None),
                error_msg=r_k2t.get('error', ''),
                time_elapsed=r_k2t['time'],
                stderr_output=r_k2t.get('stderr', None),
                other_algo_ok=r_kam['ok'],
                other_algo_distance=r_kam['distance'] if r_kam['ok'] else None,
                other_algo_time=r_kam['time'] if r_kam['ok'] else None,
            )
            summary['failures'].append(failure)
        
        if not r_kam['ok']:
            # Kamata falló - crear registro de fallo
            is_teardown = r_kam.get('teardown_error', False)
            error_type = "teardown_error" if is_teardown else ("timeout" if r_kam['timeout'] else ("crash" if r_kam['crashed'] else "error"))
            failure = FailureRecord(
                pair_index=idx,
                pred_path=str(pair.pred_path),
                target_path=str(pair.target_path),
                algorithm="kamata",
                error_type=error_type,
                exitcode=r_kam.get('exitcode', None),
                error_msg=r_kam.get('error', ''),
                time_elapsed=r_kam['time'],
                stderr_output=r_kam.get('stderr', None),
                # Preferimos como "otro" el algoritmo K2T si está OK, de lo contrario Taha si está OK
                other_algo_ok=(r_k2t['ok'] or r_taha['ok']),
                other_algo_distance=(r_k2t['distance'] if r_k2t['ok'] else (r_taha['distance'] if r_taha['ok'] else None)),
                other_algo_time=(r_k2t['time'] if r_k2t['ok'] else (r_taha['time'] if r_taha['ok'] else None)),
            )
            summary['failures'].append(failure)

        if not r_taha['ok']:
            # Taha falló - crear registro de fallo
            is_teardown = r_taha.get('teardown_error', False)
            error_type = "teardown_error" if is_teardown else ("timeout" if r_taha['timeout'] else ("crash" if r_taha['crashed'] else "error"))
            failure = FailureRecord(
                pair_index=idx,
                pred_path=str(pair.pred_path),
                target_path=str(pair.target_path),
                algorithm="taha",
                error_type=error_type,
                exitcode=r_taha.get('exitcode', None),
                error_msg=r_taha.get('error', ''),
                time_elapsed=r_taha['time'],
                stderr_output=r_taha.get('stderr', None),
                other_algo_ok=(r_k2t['ok'] or r_kam['ok']),
                other_algo_distance=(r_k2t['distance'] if r_k2t['ok'] else (r_kam['distance'] if r_kam['ok'] else None)),
                other_algo_time=(r_k2t['time'] if r_k2t['ok'] else (r_kam['time'] if r_kam['ok'] else None)),
            )
            summary['failures'].append(failure)

        # Comparación si ambos ok
        # Comparaciones por pares cuando ambos están OK
        if r_k2t['ok'] and r_kam['ok']:
            d1 = r_k2t['distance']; d2 = r_kam['distance']
            diff = abs(d1 - d2) if not (math.isinf(d1) or math.isinf(d2)) else (0.0 if math.isinf(d1) and math.isinf(d2) else float('inf'))
            summary['differences_k2t_kamata'].append(diff)
            if diff == float('inf') or diff > tolerance:
                summary['both_ok_diff'] += 1
            else:
                summary['both_ok_equal'] += 1

        if r_k2t['ok'] and r_taha['ok']:
            d1 = r_k2t['distance']; d2 = r_taha['distance']
            diff = abs(d1 - d2) if not (math.isinf(d1) or math.isinf(d2)) else (0.0 if math.isinf(d1) and math.isinf(d2) else float('inf'))
            summary['differences_k2t_taha'].append(diff)

        if r_kamata := r_kam['ok'] and r_taha['ok']:
            d1 = r_kam['distance']; d2 = r_taha['distance']
            diff = abs(d1 - d2) if not (math.isinf(d1) or math.isinf(d2)) else (0.0 if math.isinf(d1) and math.isinf(d2) else float('inf'))
            summary['differences_kamata_taha'].append(diff)

        # Si los tres están OK, comprobar igualdad conjunta
        if r_k2t['ok'] and r_kam['ok'] and r_taha['ok']:
            d_k2t = r_k2t['distance']; d_kam = r_kam['distance']; d_taha = r_taha['distance']
            eq12 = (abs(d_k2t - d_kam) <= tolerance) or (math.isinf(d_k2t) and math.isinf(d_kam))
            eq13 = (abs(d_k2t - d_taha) <= tolerance) or (math.isinf(d_k2t) and math.isinf(d_taha))
            eq23 = (abs(d_kam - d_taha) <= tolerance) or (math.isinf(d_kam) and math.isinf(d_taha))
            if eq12 and eq13 and eq23:
                summary['all_three_equal'] += 1
            else:
                summary['all_three_diff'] += 1

        # Actualizar barra
        pbar.set_postfix({
            'k2t_ok': summary['k2t_ok'], 'kamata_ok': summary['kamata_ok'], 'taha_ok': summary['taha_ok'],
            'k2t_crash': summary['k2t_crash'], 'kamata_crash': summary['kamata_crash'], 'taha_crash': summary['taha_crash']
        })

    return summary


def print_summary(summary: Dict[str, Any], tolerance: float):
    print("\n" + "="*80)
    print("RESUMEN")
    print("="*80)
    print(f"Total de pares:       {summary['total_pairs']}")
    print(f"K2T v2: ok={summary['k2t_ok']}, fails={summary['k2t_fail']} (crash={summary['k2t_crash']}, timeout={summary['k2t_timeout']})")
    print(f"Kamata: ok={summary['kamata_ok']}, fails={summary['kamata_fail']} (crash={summary['kamata_crash']}, timeout={summary['kamata_timeout']})")
    print(f"Taha:   ok={summary['taha_ok']}, fails={summary['taha_fail']} (crash={summary['taha_crash']}, timeout={summary['taha_timeout']})")
    print(f"Ambos ok (k2t vs kamata) ≈iguales (≤{tolerance}): {summary['both_ok_equal']}")
    print(f"Ambos ok (k2t vs kamata) distintos:                 {summary['both_ok_diff']}")
    print(f"Tres ok y ≈iguales (≤{tolerance}):                  {summary.get('all_three_equal', 0)}")
    print(f"Tres ok pero con diferencias:                       {summary.get('all_three_diff', 0)}")

    # Resumen de diferencias por pares
    diffs_kk = summary.get('differences_k2t_kamata', [])
    diffs_kt = summary.get('differences_k2t_taha', [])
    diffs_mt = summary.get('differences_kamata_taha', [])

    def _stats(label, arr):
        if not arr:
            return
        finite = [d for d in arr if d != float('inf')]
        infc = len(arr) - len(finite)
        if finite:
            print(f"{label}: media={np.mean(finite):.6f}, min={np.min(finite):.6f}, max={np.max(finite):.6f}, n={len(arr)}")
        if infc:
            print(f"{label}: difs infinitas={infc}")

    if diffs_kk or diffs_kt or diffs_mt:
        print("\nDiferencias por pares cuando ambos están OK:")
        _stats("k2t vs kamata", diffs_kk)
        _stats("k2t vs taha", diffs_kt)
        _stats("kamata vs taha", diffs_mt)

    # Mostrar RESUMEN de fallos con backtrace (breve)
    failures = summary.get('failures', [])
    if failures:
        def _tail_lines(text: str, max_lines: int = 20) -> Tuple[int, List[str]]:
            lines = [l for l in text.split('\n') if l is not None]
            total = len(lines)
            if total <= max_lines:
                return total, lines
            return total, lines[-max_lines:]

        print(f"\n{'='*80}")
        print("RESUMEN DE FALLOS (con backtrace breve)")
        print(f"{'='*80}")
        for i, fail in enumerate(failures, 1):
            header = f"Fallo #{i} | par={fail.pair_index} | alg={fail.algorithm} | tipo={fail.error_type} | exitcode={fail.exitcode}"
            print(header)
            if fail.stderr_output:
                total, tail = _tail_lines(fail.stderr_output, max_lines=20)
                print("  --- backtrace (últimas 20 líneas) ---")
                for ln in tail:
                    print(f"  | {ln}")
                if total > len(tail):
                    print(f"  | ... ({total - len(tail)} líneas omitidas) ...")
                print("  --- fin backtrace ---\n")
            else:
                print("  (sin stderr capturado)\n")

    # Mostrar TODOS los fallos
    failures = summary.get('failures', [])
    if failures:
        print(f"\n{'='*80}")
        print(f"TODOS LOS FALLOS DETECTADOS ({len(failures)} total)")
        print(f"{'='*80}")
        for i, fail in enumerate(failures, 1):
            print(f"\nFallo #{i}:")
            print(f"  Par índice:    {fail.pair_index}")
            print(f"  Algoritmo:     {fail.algorithm}")
            print(f"  Tipo error:    {fail.error_type}")
            print(f"  Exitcode:      {fail.exitcode}")
            print(f"  Mensaje:       {fail.error_msg}")
            print(f"  Tiempo:        {fail.time_elapsed:.3f}s")
            print(f"  pred_path:     {fail.pred_path}")
            print(f"  target_path:   {fail.target_path}")
            if fail.stderr_output:
                print(f"  === STDERR C++ OUTPUT ===")
                for line in fail.stderr_output.strip().split('\n'):
                    print(f"  | {line}")
                print(f"  === END STDERR ===")
            if fail.other_algo_ok:
                print(f"  Otro algoritmo: OK - distancia={fail.other_algo_distance:.3f}, tiempo={fail.other_algo_time:.3f}s")
            else:
                print(f"  Otro algoritmo: TAMBIÉN FALLÓ")
    else:
        print("\n✅ NO SE DETECTARON FALLOS - todos los cálculos exitosos")


def export_failures_csv(failures: List[FailureRecord], output_path: Path):
    """Exporta la lista de fallos a un archivo CSV."""
    if not failures:
        print(f"No hay fallos para exportar.")
        return
    
    with open(output_path, 'w', newline='', encoding='utf-8') as f:
        fieldnames = [
            'pair_index', 'algorithm', 'error_type', 'exitcode', 'error_msg', 
            'time_elapsed', 'pred_path', 'target_path', 'stderr_output',
            'other_algo_ok', 'other_algo_distance', 'other_algo_time'
        ]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        
        for fail in failures:
            writer.writerow(asdict(fail))
    
    print(f"\n✅ Exportados {len(failures)} fallos a: {output_path}")


def export_failures_xlsx(failures: List[FailureRecord], output_path: Path):
    """Exporta la lista de fallos a un archivo Excel (.xlsx/.xls).
    Intenta usar pandas si está disponible; si no, intenta con openpyxl.
    Si ninguna está instalada, hace fallback a CSV en el mismo nombre.
    """
    if not failures:
        print("No hay fallos para exportar.")
        return

    records = [asdict(f) for f in failures]

    # 1) Intentar con pandas
    pandas_present = False
    pandas_engine_missing = False
    try:
        import pandas as pd  # type: ignore
        pandas_present = True
        df = pd.DataFrame(records)
        try:
            # pandas elegirá el engine por extensión (.xlsx -> openpyxl)
            df.to_excel(output_path, index=False)
            print(f"\n✅ Exportados {len(failures)} fallos a (Excel): {output_path}")
            return
        except ImportError as e:
            # Probablemente falta el motor 'openpyxl' o 'xlsxwriter'
            pandas_engine_missing = True
            print(f"Advertencia: pandas está instalado pero falta un engine para escribir Excel: {e}. Intentando con openpyxl directo…")
        except Exception as e:
            print(f"Advertencia: Error exportando con pandas a Excel: {e}. Intentando con openpyxl…")
    except ImportError:
        pandas_present = False

    # 2) Intentar con openpyxl directamente
    try:
        from openpyxl import Workbook  # type: ignore
        wb = Workbook()
        ws = wb.active
        ws.title = "fallos"
        # Escribir encabezados
        headers = list(records[0].keys())
        ws.append(headers)
        # Escribir filas
        for rec in records:
            ws.append([rec.get(h) for h in headers])
        wb.save(str(output_path))
        print(f"\n✅ Exportados {len(failures)} fallos a (Excel/openpyxl): {output_path}")
        return
    except ImportError:
        if pandas_present and pandas_engine_missing:
            print("Advertencia: Falta 'openpyxl' para escribir Excel (.xlsx). Instálalo para habilitar la exportación a Excel. Se exportará como CSV.")
        else:
            print("Advertencia: No se encontró 'openpyxl'. Se exportará como CSV.")
    except Exception as e:
        print(f"Advertencia: Error exportando con openpyxl: {e}. Se exportará como CSV.")

    # 3) Fallback a CSV
    csv_path = output_path.with_suffix('.csv')
    export_failures_csv(failures, csv_path)


def main():
    ap = argparse.ArgumentParser(description='Comparar Hausdorff (k2t_maxheap_v2 vs kamata) sobre máscaras reales .pt con aislamiento por subproceso')
    ap.add_argument('--dataset-dir', type=str, default=str(REPO_ROOT / 'Dataset' / 'dataset_2_norm_sin_aug' / 'mascaras'), help='Directorio con subcarpetas de pacientes y archivos .pt')
    ap.add_argument('--max-pairs', type=int, default=1000, help='Número máximo de pares a evaluar')
    ap.add_argument('--per-patient-limit', type=int, default=None, help='Límite de archivos por paciente (por ejemplo 20)')
    ap.add_argument('--timeout', type=float, default=5.0, help='Timeout por cálculo (segundos)')
    ap.add_argument('--tolerance', type=float, default=1e-6, help='Tolerancia para considerar resultados iguales')
    ap.add_argument('--shuffle', action='store_true', help='Barajar el orden de pacientes')
    ap.add_argument('--max-level', type=int, default=11, help='max_level para K2T v2/Taha')
    ap.add_argument('--lambda-param', type=int, default=3, help='lambda para Kamata')
    ap.add_argument('--export-failures', type=str, default=None, help='Ruta del archivo para exportar fallos (.csv o .xlsx), p.ej.: failures.xlsx')
    args = ap.parse_args()

    dataset_dir = Path(args.dataset_dir)
    if not dataset_dir.exists():
        print(f"ERROR: No existe {dataset_dir}")
        sys.exit(2)

    pairs = find_mask_pairs(dataset_dir, max_pairs=args.max_pairs, per_patient_limit=args.per_patient_limit, shuffle=args.shuffle)
    print(f"Encontrados {len(pairs)} pares para evaluar en {dataset_dir}")
    if not pairs:
        print("No hay pares para procesar. Revisa el directorio.")
        sys.exit(0)

    # Ejecutar comparación
    summary = compare_algorithms_on_pairs(pairs, timeout=args.timeout, tolerance=args.tolerance, max_level=args.max_level, lambda_param=args.lambda_param)
    print_summary(summary, args.tolerance)
    
    # Exportar fallos si se especificó (detecta por extensión .csv o .xlsx)
    if args.export_failures:
        export_path = Path(args.export_failures)
        if export_path.suffix.lower() in ('.xlsx', '.xls'):
            export_failures_xlsx(summary.get('failures', []), export_path)
        else:
            export_failures_csv(summary.get('failures', []), export_path)

    # Sugerencias rápidas
    print("\nSUGERENCIAS:")
    if summary['kamata_crash'] > 0:
        print("  - Kamata presentó crashes. Evitarlo en entrenamiento o incrementar aislamiento/frecuencia.")
    if summary['k2t_crash'] > 0:
        print("  - K2T también presentó crashes: revisar max_level o datos.")
    if summary['both_ok_diff'] > 0:
        print("  - Hay diferencias entre algoritmos. Revisa tolerancia o validez matemática esperada.")


if __name__ == '__main__':
    # Asegurar método spawn para aislar correctamente procesos en Linux
    try:
        mp.set_start_method('spawn')
    except RuntimeError:
        pass
    try:
        main()
    except KeyboardInterrupt:
        print("\nInterrumpido por el usuario.")

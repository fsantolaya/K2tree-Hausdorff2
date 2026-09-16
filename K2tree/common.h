//
// Created by fernando on 5/11/25.
//

#ifndef COMMON_H
#define COMMON_H
#include <queue>
#include <limits>

/*
 * param n: tamaño del dataset
 * param k: el porcentaje a descartar. ejemplo 5, para 5%,.
 */
inline uint32_t calculaDescartados(uint32_t n, int k) {
    return static_cast<uint32_t>(std::ceil((k/100.0) * n));
}

typedef struct sArea {
    uint32_t x1, x2, y1, y2;
} SpatialArea;

typedef struct sElementQueue {
    long int sTree;
    SpatialArea area;
    double distancia; //la distancia...
} ElementQueue;

typedef struct sCandidateQueue {
    long int oid;
    long int x;
    long int y;
    double priority;
} CandidateElement;
/*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 * Min Heap comparator
 */
struct minHeapComparator {
    bool operator()(ElementQueue i, ElementQueue j) {
        return i.distancia > j.distancia;
    }
};

typedef struct sPriorityQueue {
    priority_queue<ElementQueue, std::vector<ElementQueue>, minHeapComparator> pPila;
    int bandera;
} PriorityQueue;

inline SpatialArea getSubArea(SpatialArea a, int i) {
    SpatialArea resp;
    switch (i) {
        case 0:
            resp.x1 = a.x1;
            resp.x2 = (a.x1 + a.x2) / 2;
            resp.y1 = a.y1;
            resp.y2 = (a.y1 + a.y2) / 2;
            break;
        case 1:
            resp.x1 = a.x1;
            resp.x2 = (a.x1 + a.x2) / 2;
            resp.y1 = ((a.y1 + a.y2) / 2) + 1;
            resp.y2 = a.y2;

            break;
        case 2:
            resp.x1 = ((a.x1 + a.x2) / 2) + 1;
            resp.x2 = a.x2;
            resp.y1 = a.y1;
            resp.y2 = (a.y1 + a.y2) / 2;

            break;
        case 3:
            resp.x1 = ((a.x1 + a.x2) / 2) + 1;
            resp.x2 = a.x2;
            resp.y1 = ((a.y1 + a.y2) / 2) + 1;
            resp.y2 = a.y2;
            break;
    }
    return resp;
}
/*
inline double maxDistSinSqrt(Point p, SpatialArea a) {
    // Usamos el tipo de dato de las coordenadas para las restas
    // y luego std::abs para obtener el valor absoluto correcto.
    long long diff_x1 = (long long)p.getX() - a.x1;
    long long diff_x2 = (long long)p.getX() - a.x2;

    // Calculamos el valor absoluto de cada diferencia.
    // Usamos long long para tener un amplio rango.
    uint64_t dist_x1 = (uint64_t)std::abs(diff_x1);
    uint64_t dist_x2 = (uint64_t)std::abs(diff_x2);

    // dx es la máxima distancia absoluta en el eje X
    uint64_t dx = std::max(dist_x1, dist_x2);

    // 2. Obtener la diferencia absoluta máxima en Y (dy)
    long long diff_y1 = (long long)p.getY() - a.y1;
    long long diff_y2 = (long long)p.getY() - a.y2;

    uint64_t dist_y1 = (uint64_t)std::abs(diff_y1);
    uint64_t dist_y2 = (uint64_t)std::abs(diff_y2);

    // dy es la máxima distancia absoluta en el eje Y
    uint64_t dy = std::max(dist_y1, dist_y2);

    // 3. Devolver la distancia euclidiana al cuadrado (sin overflow)
    // El casting a double ANTES de la multiplicación es correcto y necesario
    // para evitar el overflow en el cálculo del cuadrado.
    return ((double)dx * dx) + ((double)dy * dy);
} */
inline double maxDistSinSqrt(Point &p, const SpatialArea &a) {
    double dx = std::max(
        std::abs((double)p.getX() - (double)a.x1),
        std::abs((double)p.getX() - (double)a.x2)
    );
    double dy = std::max(
        std::abs((double)p.getY() - (double)a.y1),
        std::abs((double)p.getY() - (double)a.y2)
    );
    return dx * dx + dy * dy;
}
inline double minDistSinSqrt(Point p, SpatialArea a) {
    uint64_t x = p.getX();
    uint64_t y = p.getY();

    // Si el punto está DENTRO del área, la distancia mínima es 0.
    if (x >= a.x1 && x <= a.x2 && y >= a.y1 && y <= a.y2) {
        return 0.0;
    }

    // Si no está dentro, procedemos con los cálculos de la distancia al punto más cercano.

    uint64_t dx = 0;
    // La distancia en X es 0 si el punto está alineado (a.x1 <= x <= a.x2),
    // o la distancia al borde más cercano si está fuera.
    if (x < a.x1) {
        dx = a.x1 - x;
    } else if (x > a.x2) {
        dx = x - a.x2;
    }

    uint64_t dy = 0;
    // La distancia en Y es 0 si el punto está alineado (a.y1 <= y <= a.y2),
    // o la distancia al borde más cercano si está fuera.
    if (y < a.y1) {
        dy = a.y1 - y;
    } else if (y > a.y2) {
        dy = y - a.y2;
    }

    // El resultado es la suma de los cuadrados de las distancias (0 si está alineado).
    // Usamos el casting a double para prevenir overflow.
    return ((double) dx * dx) + ((double) dy * dy);
}

/*Funcion que calcula la mayor distancia entre areas*/
/*inline double maxDistAreas(SpatialArea s, SpatialArea b) {
    Point p;
    double d, d2, d3, d4;
    //Esto debemos optimizarlo
    //Obtenemos el primer vertice
    p.setX(s.x1);
    p.setY(s.y1);
    d = maxDistSinSqrt(p, b);
    //Obtenemos el segundo vertice
    p.setX(s.x1);
    p.setY(s.y2);
    d2 = maxDistSinSqrt(p, b);
    if (d2 > d) {
        d = d2;
    }
    //Obtenemos el tercer vertice
    p.setX(s.x2);
    p.setY(s.y1);
    d3 = maxDistSinSqrt(p, b);
    if (d3 > d) {
        d = d3;
    }
    //Obtenemos el cuarto vertice
    p.setX(s.x2);
    p.setY(s.y2);
    d4 = maxDistSinSqrt(p, b);
    if (d4 > d) {
        d = d4;
    }
    return d;
}*/
inline double maxDistAreas(const SpatialArea &s, const SpatialArea &b) {
    double dx = std::max(
        std::abs((double)s.x1 - (double)b.x2),
        std::abs((double)s.x2 - (double)b.x1)
    );
    double dy = std::max(
        std::abs((double)s.y1 - (double)b.y2),
        std::abs((double)s.y2 - (double)b.y1)
    );
    return dx * dx + dy * dy;
}
inline void nnMax(MREP2 *rep, Point q, double &max) {
    priority_queue<ElementQueue, std::vector<ElementQueue>, minHeapComparator> pQueue;
    double c = std::numeric_limits<double>::max(); //
    ElementQueue e;
    e.sTree = -1;
    e.area.x1 = 0;
    //el 2 es porque k = 2, reemplazar por K.
    e.area.x2 = pow(K, rep->maxLevel + 1) - 1;
    e.area.y1 = e.area.x1;
    e.area.y2 = e.area.x2;
    e.distancia = maxDistSinSqrt(q, e.area); //Se calcula la maxima distancia hacia los vertices
    long int subTreeIndex;
    double minDis2Child;
    pQueue.push(e);
    while (!pQueue.empty()) {
        e = pQueue.top();
        pQueue.pop();
        if (isLeaf(rep, e.sTree)) {
            //si es hoja de último nivel
            if ((e.distancia <= max)) {
                //return max;
                return;
            } else {
                if (e.distancia < c) {
                    c = e.distancia;
                }
            }
            //cout << "HOJA?: " << e.priority << endl;
        } else {
            subTreeIndex = firstChild(rep, e.sTree);
            //child function return -1 if sTree no have any child
            //no tiene hijo si en la posición e.sTreee hay un 0.

            for (int i = 0; i < (K * K); i++) {
                if (!esCero(rep, subTreeIndex + i)) {
                    ElementQueue child;
                    child.sTree = subTreeIndex + i;
                    child.area = getSubArea(e.area, i);
                    child.distancia = maxDistSinSqrt(q, child.area);
                    if (child.distancia <= max) {
                        //return max;
                        return;
                    }
                    minDis2Child = minDistSinSqrt(q, child.area);
                    if (minDis2Child < c) {
                        pQueue.push(child);
                    }
                }
            }
        }
    }
    max = c;
   // cout << "MAX en nnmax: " << max<< endl;
}

#endif //COMMON_H

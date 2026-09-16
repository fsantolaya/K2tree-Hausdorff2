//
// Created by fernando on 5/11/25.
//
#include "K2tree.h"
#include <queue>
#include <HausdorffHDK3.h>
#include <common.h>
#include <limits>

using namespace std;

int heapMaxElementsHDK = 0; // Definición
int exitHeapElementsHDK = 0; // Definición


/* agregados por Fernando Santolaya para rastrear tamaños del heap */
void saveMaxPqueue(unsigned long num) {
    if (num > heapMaxElementsHDK) {
        heapMaxElementsHDK = num;
    }
}
void saveExitHeap(unsigned long num) {
    exitHeapElementsHDK = num;
}
double isCandidate(ElementQueue eq, MREP2 *B, double supermax) {
    priority_queue<ElementQueue, std::vector<ElementQueue>, minHeapComparator> pQueue;
    long int subTreeIndex;
    ElementQueue e;
    e.sTree = -1;
    e.area.x1 = 0;
    //el 2 es porque k = 2, reemplazar por K.
    e.area.x2 = pow(K, B->maxLevel + 1) - 1;
    e.area.y1 = e.area.x1;
    e.area.y2 = e.area.x2;
    pQueue.push(e);
    while (!pQueue.empty()) {
        e = pQueue.top();
        pQueue.pop();
        if (isLeaf(B, e.sTree)) {
            //return true;
            //return -1;
            return e.distancia;
        } else {
            subTreeIndex = firstChild(B, e.sTree);
            for (int i = 0; i < (K * K); i++) {
                if (!esCero(B, subTreeIndex + i)) {
                    ElementQueue child;
                    child.sTree = subTreeIndex + i;
                    child.area = getSubArea(e.area, i);
                    child.distancia = maxDistAreas(eq.area, child.area);
                    if (child.distancia <= supermax) {
                        //return child.priority;
                        //return false;
                        return -1;
                    }
                    pQueue.push(child);
                }
            }
        }
    }
    return -1;
}

//este es el hausdorff detonado con caleta de poda!!!!
void hdkMaxHeapv2(MREP2 *A, MREP2 *B, double &supermax) {
    priority_queue<ElementQueue, std::vector<ElementQueue>, maxHeapComparatorHD> pQueue;
    //Calculamos la region de A
    ElementQueue aa;
    aa.sTree = -1;
    aa.area.x1 = 0;
    //el 2 es porque k = 2, reemplazar por K.
    aa.area.x2 = pow(K, A->maxLevel + 1) - 1;
    aa.area.y1 = aa.area.x1;
    aa.area.y2 = aa.area.x2;
    aa.distancia = A->numberOfNodes * sqrt(2); // la diagonal es la mayor distancia posible..
    int contador = 0;
    long int subTreeIndex;
    PriorityQueue pfilaB;
    pQueue.push(aa);
    while (!pQueue.empty()) {
        saveMaxPqueue(pQueue.size()); // para saber el maximo ocupado por pqueue y reportar el espacio ocupado..
        aa = pQueue.top();
        pQueue.pop();
        /* Si la mayor distancia posible del cuadrante aa es menor que supermax
         * ningun cuadrante del heap (pqueue) mejorará el resultado conocido y por tanto se acaba la busqueda.
          * */
        if (aa.distancia <= supermax) {
            saveExitHeap(pQueue.size()); //agregado por fernando.
            return;
        }
        //Aqui verificamos si es hoja.
        if (isLeaf(A, aa.sTree)) {
            //cout << "Hoja" << endl;
            Point q;
            q.setX(aa.area.x1);
            q.setY(aa.area.y1);
            double aux = supermax;
            contador++;
            nnMax(B, q, supermax);
            if ((aux >= supermax)) {
                //supermax es pasada por referencia, se actualiza sola
                supermax = aux; //Ahora bien, si no mejoramos supermax, debemos volverla a su valor anterior
            }
        } else {
            subTreeIndex = firstChild(A, aa.sTree);
            for (int i = 0; i < (K * K); i++) {
                if (!esCero(A, subTreeIndex + i)) {
                    ElementQueue child;
                    child.sTree = subTreeIndex + i;
                    child.area = getSubArea(aa.area, i);
                    if ((child.distancia = isCandidate(child, B, supermax)) != -1) {
                        pQueue.push(child);
                    }
                }
            }
        }
    }
    saveExitHeap(pQueue.size()); //agregado por fernando.

    //cout << "N° de Puntos MaxHeap: " << contador << endl;
}
void hdkMaxHeapv295(MREP2 *A, MREP2 *B, std::priority_queue<double,std::vector<double>,std::greater<double>> &supermax) {
    priority_queue<ElementQueue, std::vector<ElementQueue>, maxHeapComparatorHD> pQueue;

    //Calculamos la region de A
    ElementQueue aa;
    aa.sTree = -1;
    aa.area.x1 = 0;
    //el 2 es porque k = 2, reemplazar por K.
    aa.area.x2 = pow(K, A->maxLevel + 1) - 1;
    aa.area.y1 = aa.area.x1;
    aa.area.y2 = aa.area.x2;
    aa.distancia = A->numberOfNodes * sqrt(2); // la diagonal es la mayor distancia posible..
    //int contador = 0;
    long int subTreeIndex;
    PriorityQueue pfilaB;
    pQueue.push(aa);
    while (!pQueue.empty()) {
        saveMaxPqueue(pQueue.size()); // para saber el maximo ocupado por pqueue y reportar el espacio ocupado..
        aa = pQueue.top();
        pQueue.pop();
        /* Si la mayor distancia posible del cuadrante aa es menor que supermax
         * ningun cuadrante del heap (pqueue) mejorará el resultado conocido y por tanto se acaba la busqueda.
          * */
        if (aa.distancia <= supermax.top()) {  //early break
            saveExitHeap(pQueue.size()); //agregado por fernando.
            return;
        }
        //Aqui verificamos si es hoja.
        if (isLeaf(A, aa.sTree)) {
            //cout << "Hoja" << endl;
            Point q;
            q.setX(aa.area.x1);
            q.setY(aa.area.y1);
            double aux = supermax.top();
           // contador++;
          //  cout << "aux antes es: " << aux << endl;
            nnMax(B, q, aux);
         //   cout << "aux es: "<< aux << endl;
            if ((aux > supermax.top())) {
                //encontramos un mejor candidato que el peor que estaba en el heap.
                supermax.pop();
                supermax.push(aux);
            }
        } else {
            subTreeIndex = firstChild(A, aa.sTree);
            for (int i = 0; i < (K * K); i++) {
                if (!esCero(A, subTreeIndex + i)) {
                    ElementQueue child;
                    child.sTree = subTreeIndex + i;
                    child.area = getSubArea(aa.area, i);
                    if ((child.distancia = isCandidate(child, B, supermax.top())) != -1) {
                        pQueue.push(child);
                    }
                }
            }
        }
    }
    saveExitHeap(pQueue.size()); //agregado por fernando.

    //cout << "N° de Puntos MaxHeap: " << contador << endl;
}

double callerDirect_HDK3_95(MREP2 *A, MREP2 *B) {
    uint32_t descartar = calculaDescartados(A->numberOfEdges,5);
    std::vector<double> init(descartar, 0.0);  // O(n)
    std::priority_queue<double, std::vector<double>, std::greater<double>> supermax(
        init.begin(), init.end()             // O(n) heapify
    );
    hdkMaxHeapv295(A, B, supermax);
    return sqrt(supermax.top());
}
//*****************************Hausdorff K2TREE V2**************************************************************
//esta es el ultimo hausdorff con caleta de poda, hausdorffDistHDK3MaxHeapv2
double callerDirect_HDK3(MREP2 *A, MREP2 *B) {
    double supermax = 0.0;
    hdkMaxHeapv2(A, B, supermax);
    return sqrt(supermax);
}

int getHeapMaxElementsHDK() {
    return heapMaxElementsHDK;
}

int getHeapExitElementsHDK() {
    return exitHeapElementsHDK;
}
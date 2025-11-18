//
// Created by fernando on 5/11/25.
//
//-------------------------invento de miguel romero..:)  dont work..---------------------------

#include <HausdorffRomero.h>
#include <common.h>
#include <K2tree.h>

int heapMaxElements = 0; // Definición
int exitHeapElements = 0; // Definición

/* agregados por Fernando Santolaya para rastrear tamaños del heap */
void saveMaxPqueueR(unsigned long num) {
    if (num > heapMaxElements) {
        heapMaxElements = num;
    }
}
void saveExitHeapR(unsigned long num) {
    exitHeapElements = num;
}
double isCandidateSHD(const ElementQueueSHD &eq, MREP2 *B, double &supermax) {
    priority_queue<ElementQueueSHD, std::vector<ElementQueueSHD>, minHeapComparatorSHD> pQueue;
    long int subTreeIndex;
    ElementQueueSHD e;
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
            return e.priority;
        } else {
            subTreeIndex = firstChild(B, e.sTree);
            for (int i = 0; i < (K * K); i++) {
                if (!esCero(B, subTreeIndex + i)) {
                    ElementQueueSHD child;
                    child.sTree = subTreeIndex + i;
                    child.area = getSubArea(e.area, i);
                    child.priority = maxDistAreas(eq.area, child.area);
                    if (child.priority <= supermax) {
                        //return false;
                        return -1;
                    }
                    pQueue.push(child);
                }
            }
        }
    }
    //significa que B está vacío.
    return -1;
}
////////////////////////////////////////
//-------------------------------------------------------------------------------------------------------------------------------
// D I S T A N C I A  S I M E T R I C A  D E  H A U S D O R F  B A S A D O  E N   H D K P 2
//------------------------------------------------------------------------------------------------------------------------------
// Calcula la distancia simétrica de hausdorff.
// este código está en estado inicial. No usar, porque no calcula la simetrica aún.
//////////////////////////////////////////////////////////////////
/// AQUI MODIFICO PARA CREAR LA VERSIÓN QUE CALCULA HDSIM.
//este es el hausdorff detonado con caleta de poda!!!!
//VERSION 2D

//Aqui se busca el punto más cercano en "B" de un área de "A". Si el sentido es de B->A,
//cambian los roles en la llamada, aunque internamente se llama B. retorna -1 si no se
//puede mejorar el supermax (early break).
void symmetricHausdorffDistance2D(MREP2 *A, MREP2 *B, double &supermax) {
    priority_queue<ElementQueueSHD, std::vector<ElementQueueSHD>, maxHeapComparatorSHD> pQueue;
    //Calculamos la region de A
    ElementQueueSHD aa;
    aa.direccion = '>'; //A-->B
    //inicialmente ambos cuadrantes son iguales, solo cambia la dirección
    aa.sTree = -1;
    aa.area.x1 = 0;
    aa.area.x2 = pow(K, A->maxLevel + 1) - 1;
    aa.area.y1 = aa.area.x1;
    aa.area.y2 = aa.area.x2;
    aa.priority = A->numberOfNodes * sqrt(2); // la diagonal es la mayor distancia posible..
    pQueue.push(aa);

    //Calculamos la region de B
    ElementQueueSHD bb;
    bb.direccion = '<'; //B-->A
    //inicialmente ambos cuadrantes son iguales, solo cambia la dirección
    bb.sTree = -1;
    bb.area.x1 = 0;
    bb.area.x2 = pow(K, B->maxLevel + 1) - 1;
    bb.area.y1 = bb.area.x1;
    bb.area.y2 = bb.area.x2;
    bb.priority = B->numberOfNodes * sqrt(2); // la diagonal es la mayor distancia posible..
    pQueue.push(bb);

    long int subTreeIndex;

    while (!pQueue.empty()) {
        // para saber el maximo ocupado por pqueue y reportar el espacio ocupado..
        saveMaxPqueueR(pQueue.size());
        aa = pQueue.top();
        //hay que reemplazar toda ocurrencia de A con k2treeA
        //que será A o B, según corresponda a la dirección
        MREP2 *k2treeA = aa.direccion == '>' ? A : B;
        MREP2 *k2treeB = aa.direccion == '>' ? B : A;
        // y la fhecla no va al reves? No, porque es el B, si va > es A->B
        //'>' caso normal(K2treeA=A, K2treeB=B), sino al reves.
        pQueue.pop();
        /* Si la mayor distancia posible del cuadrante aa es menor que supermax
         * ningun cuadrante del heap (pqueue) mejorará el resultado conocido y por tanto se acaba la busqueda.
          * */
        if (aa.priority <= supermax) {
            saveExitHeapR(pQueue.size()); //agregado por fernando.
            return;
        }
        //Aqui verificamos si es hoja.
        if (isLeaf(k2treeA, aa.sTree)) {
            //cout << "Hoja" << endl;
            Point q(aa.area.x1, aa.area.y1);
            double aux = supermax;
            nnMax(k2treeB, q, supermax);
            if ((aux >= supermax)) {
                //supermax es pasada por referencia, se actualiza sola
                supermax = aux; //Ahora bien, si no mejoramos supermax, debemos volverla a su valor anterior
            }
        } else {
            //hay que reemplazar toda ocurrencia de A con k2treeA
            //que será A o B, según corresponda a la dirección
            MREP2 *k2treeA = aa.direccion == '>' ? A : B;
            subTreeIndex = firstChild(k2treeA, aa.sTree);
            for (int i = 0; i < (K * K); i++) {
                if (!esCero(k2treeA, subTreeIndex + i)) {
                    ElementQueueSHD child;
                    //el hijo mantiene la dirección del cálculo del padre.
                    child.direccion = aa.direccion;
                    child.sTree = subTreeIndex + i;
                    child.area = getSubArea(aa.area, i);
                    MREP2 *k2treeB = aa.direccion == '>' ? B : A;
                    //TODO: Revisar bien este paso...
                    //isCandidateSHD indica -1 si no es candidato, en caso de serlo,
                    //refina la distancia del cuadrante child al punto más cercano y real
                    //en el k2tree correspondiente al sentido de la búsqueda.
                    if ((child.priority = isCandidateSHD(child, k2treeB, supermax)) != -1) {
                        pQueue.push(child);
                    }
                }
            }
        }
    }
    saveExitHeapR(pQueue.size()); //agregado por fernando.
}
double symmetricHausdorffDistance2D(MREP2 *A, MREP2 *B) {
    double supermax = 0.0;
    symmetricHausdorffDistance2D(A, B, supermax);
    return sqrt(supermax);
}

int getHeapMaxElementsR() {
    return heapMaxElements;
}

int getHeapExitElementsR() {
    return exitHeapElements;
}
//
// Created by fernando on 5/11/25.
//

#include "HausdorffNutanon.h"
#include "K2tree.h"
#include <limits>

using namespace std;
uint32_t calcularAncho(uint8_t level, uint32_t n) {
    return n / (uint32_t) 1 << level;
}

// Distancia mínima al cuadrado entre dos MBR (sin sqrt)
double minMinDist2(const cuadrante &a, const cuadrante &b) {
    uint64_t dx = 0;
    if (a.x2 < b.x1)
        dx = b.x1 - a.x2;
    else if (b.x2 < a.x1)
        dx = a.x1 - b.x2;

    uint64_t dy = 0;
    if (a.y2 < b.y1)
        dy = b.y1 - a.y2;
    else if (b.y2 < a.y1)
        dy = a.y1 - b.y2;

    return  ((double)dx * dx + (double)dy * dy);
}
// Distancia máxima al cuadrado entre dos MBR (sin sqrt)
double maxMaxDist2(const cuadrante &a, const cuadrante &b) {
    uint64_t dx = std::max(std::abs((long) a.x1 - (long) b.x2),
                       std::abs((long) a.x2 - (long) b.x1));
    uint64_t dy = std::max(std::abs((long) a.y1 - (long) b.y2),
                       std::abs((long) a.y2 - (long) b.y1));

    return ((double)dx * dx + (double)dy * dy);
}
void expandM(NutaNode &M, MaxPQ &pq, MinPQ &sp, MREP2 *A, MREP2 *B) {
        MREP2 *tree = M.isA ? A : B; // Árbol de M
        long int subTreeIndex = firstChild(tree, M.posInBitmap);
        for (int i = 0; i < K * K; ++i) {
            if (!esCero(tree, subTreeIndex + i)) {
                NutaNode child;
                child.level = M.level + 1;
                child.area = getSubArea(M.area, i);
                child.isA = M.isA;
                child.posInBitmap = subTreeIndex + i;

                double minUB = std::numeric_limits<double>::max();
                auto spT = sp; // copiamos heap de S del nodo padre

                MinPQ spFiltered;

                while (!spT.empty()) {
                    MinHeapElement elem = spT.top();
                    spT.pop();

                    double lb = minMinDist2(elem.node.area, child.area);
                    spFiltered.push(MinHeapElement(elem.node, lb));

                    double ubT = maxMaxDist2(elem.node.area, child.area);
                    minUB = std::min(minUB, ubT);
                }

                pq.push(pqElement(child, minUB, spFiltered));
            }
        }
}
void expandM2(NutaNode &M, MaxPQ &pq, MinPQ &sp, MREP2 *A, MREP2 *B) {
    MREP2 *tree = M.isA ? A : B; // Árbol de M
    long int subTreeIndex = firstChild(tree, M.posInBitmap);
    for (int i = 0; i < K * K; ++i) {
        if (!esCero(tree, subTreeIndex + i)) {
            NutaNode child;
            child.level = M.level + 1;
            child.area = getSubArea(M.area, i);
            child.isA = M.isA;
            child.posInBitmap = subTreeIndex + i;
            double minUB = std::numeric_limits<double>::max();
            MinPQ spFiltered;
            auto spT = sp; // copiamos heap de S del nodo padre
            while (!spT.empty()) {
                MinHeapElement elem = spT.top();
                spT.pop();
                double ubT = maxMaxDist2(elem.node.area, child.area);
                minUB = std::min(minUB, ubT);
                double mind = minMinDist2(elem.node.area, child.area);
                if (mind <= minUB) {
                    spFiltered.push(MinHeapElement(elem.node, mind));
                }else {
                    break;
                }
            }
            pq.push(pqElement(child, minUB, spFiltered));
        }
    }
}
void expandM3(NutaNode &M, MaxPQ &pq, MinPQ &sp, MREP2 *A, MREP2 *B) {
    MREP2 *tree = M.isA ? A : B; // Árbol de M
    long int subTreeIndex = firstChild(tree, M.posInBitmap);
    double minUB = MAX_DOUBLE;
    std::vector<MinHeapElement> elementillos;
    elementillos.reserve(sp.size());
    for (int i = 0; i < K * K; ++i) {
        if (!esCero(tree, subTreeIndex + i)) {
            NutaNode child;
            child.level = M.level + 1;
            child.area = getSubArea(M.area, i);
            child.isA = M.isA;
            child.posInBitmap = subTreeIndex + i;
            minUB = MAX_DOUBLE;
            for (auto& elem : sp) {
                double ubT = maxMaxDist2(elem.node.area, child.area);
                minUB = std::min(minUB, ubT);
                double mind = minMinDist2(elem.node.area, child.area);
                if (mind <= minUB) {
                    elementillos.push_back(MinHeapElement(elem.node, mind));
                }else {
                    break;
                }
            }
            std::make_heap(elementillos.begin(), elementillos.end(), MinComparatorNuta{});
            MinPQ spFiltered(MinComparatorNuta{}, std::move(elementillos));
            pq.push(pqElement(child, minUB, spFiltered));
        }
    }
}

void expandS(NutaNode &nodeM, MaxPQ &pq, MinPQ &sp, double upperBound, MREP2 *A, MREP2 *B) {
    if (sp.empty()) return;

    MinHeapElement minElem = sp.top();
    sp.pop();

    MREP2 *tree = minElem.node.isA ? A : B;
    long int subTreeIndex = firstChild(tree, minElem.node.posInBitmap);

    double minUB = upperBound;

    for (int i = 0; i < K * K; ++i) {
        if (!esCero(tree, subTreeIndex + i)) {
            NutaNode child;
            child.level = minElem.node.level + 1;
            child.area = getSubArea(minElem.node.area, i);
            child.isA = minElem.node.isA;
            child.posInBitmap = subTreeIndex + i;

            double lb = minMinDist2(nodeM.area, child.area);
            sp.push(MinHeapElement(child, lb));

            double ubT = maxMaxDist2(nodeM.area, child.area);
            minUB = std::min(minUB, ubT);
        }
    }

    // Actualizamos PQ con el mismo nodo M, pero con nuevo UB y heap
    pq.push(pqElement(nodeM, minUB, sp));
}

unsigned int getHeight(NutaNode e, MREP2 *A, MREP2 *B) {
    return e.isA ? (A->maxLevel - e.level) : (B->maxLevel - e.level);
}

bool isPoint(const NutaNode &node, MREP2 *A, MREP2 *B) {
    if (node.isA) {
        return node.level == A->maxLevel;
    }
    return node.level == B->maxLevel;
}

bool isPoints(const NutaNode &node, const NutaNode &nodeB, MREP2 *A, MREP2 *B) {
    // Caso 1: node es de A y nodeB es de B
    if (node.isA && node.level == A->maxLevel &&
        !nodeB.isA && nodeB.level == B->maxLevel) {
        return true;
    }

    // Caso 2: node es de B y nodeB es de A
    if (!node.isA && node.level == B->maxLevel &&
        nodeB.isA && nodeB.level == A->maxLevel) {
        return true;
    }

    return false;
}

//solo para depuracion
void validatePQElement(const pqElement &elemento) {
    bool todoOk = true;

    auto spCopy = elemento.sp;
    while (!spCopy.empty()) {
        auto e = spCopy.top();
        spCopy.pop();
        if (e.node.isA == elemento.node.isA) {
            todoOk = false;
            break;
        }
    }

    if (todoOk) {
        std::cout << "PQ element de "
                << (elemento.node.isA ? "A" : "B")
                << " -> Todos los S nodes pertenecen al árbol opuesto ✅" << std::endl;
    } else {
        std::cout << "PQ element de "
                << (elemento.node.isA ? "A" : "B")
                << " -> ERROR: hay S nodes del mismo árbol ⚠" << std::endl;
    }
}

double symetricNutanon(MREP2 *A, MREP2 *B) {
    uint32_t max = pow(K, A->maxLevel + 1) - 1;
    //esto esta bien calculado. va del 0 a N-1, siendo N el tamaño de la matriz.
    uint32_t max2 = pow(K, B->maxLevel + 1) - 1;
    //esto esta bien calculado. va del 0 a N-1, siendo N el tamaño de la matriz.

    cuadrante Ra = {0, max, 0, max};
    cuadrante Rb = {0, max2, 0, max2};

    NutaNode sNA, sNB;

    sNA.level = -1;
    sNA.area = Ra;
    sNA.isA = true;
    sNA.posInBitmap = -1;

    sNB.level = -1;
    sNB.area = Rb;
    sNB.isA = false;
    sNB.posInBitmap = -1;

    double lb = minMinDist2(Ra, Rb); //lowerbound
    double ub = maxMaxDist2(Ra, Rb); //upperbound

    //minHeap
    MinPQ spAtoB;
    MinPQ spBtoA;

    MinHeapElement e(sNB, lb);
    MinHeapElement z(sNA, lb);

    spAtoB.push(e);
    spBtoA.push(z);

    //maxHeap
    MaxPQ pq;
    pqElement aux1(sNA, ub, spAtoB);
    pqElement aux2(sNB, ub, spBtoA);

    pq.push(aux1);
    pq.push(aux2);

    while (!pq.empty()) {
        pqElement elemento = pq.top();
        pq.pop();
        //validatePQElement(elemento);

        if (elemento.sp.empty()) continue;

        MinHeapElement minElem = elemento.sp.top();

        if (isPoint(elemento.node, A, B) && isPoint(minElem.node, A, B)) {
            return sqrt(elemento.upperBound);
        }

        unsigned int hm = getHeight(elemento.node, A, B);
        unsigned int hs = getHeight(minElem.node, A, B);

        if (hm > hs) {
            expandM(elemento.node, pq, elemento.sp, A, B); // sp copiada
        } else {
            expandS(elemento.node, pq, elemento.sp, elemento.upperBound, A, B);
        }
    }

    return 0; //tecnicamente no debiera caer aquí...
}

double symetricNutanon2(MREP2 *A, MREP2 *B) {
    uint32_t max = pow(K, A->maxLevel + 1) - 1;
    //esto esta bien calculado. va del 0 a N-1, siendo N el tamaño de la matriz.
    uint32_t max2 = pow(K, B->maxLevel + 1) - 1;
    //esto esta bien calculado. va del 0 a N-1, siendo N el tamaño de la matriz.

    cuadrante Ra = {0, max, 0, max};
    cuadrante Rb = {0, max2, 0, max2};

    NutaNode sNA, sNB;

    sNA.level = -1;
    sNA.area = Ra;
    sNA.isA = true;
    sNA.posInBitmap = -1;

    sNB.level = -1;
    sNB.area = Rb;
    sNB.isA = false;
    sNB.posInBitmap = -1;

    double lb = minMinDist2(Ra, Rb); //lowerbound
    double ub = maxMaxDist2(Ra, Rb); //upperbound

    //minHeap
    MinPQ spAtoB;
    MinPQ spBtoA;

    MinHeapElement e(sNB, lb);
    MinHeapElement z(sNA, lb);

    spAtoB.push(e);
    spBtoA.push(z);

    //maxHeap
    MaxPQ pq;
    pqElement aux1(sNA, ub, spAtoB);
    pqElement aux2(sNB, ub, spBtoA);

    pq.push(aux1);
    pq.push(aux2);

    while (!pq.empty()) {
        pqElement elemento = pq.top();
        pq.pop();
        //validatePQElement(elemento);

        if (elemento.sp.empty()) continue;

        MinHeapElement minElem = elemento.sp.top();

        if (isPoint(elemento.node, A, B) && isPoint(minElem.node, A, B)) {
            return sqrt(elemento.upperBound);
        }

        unsigned int hm = getHeight(elemento.node, A, B);
        unsigned int hs = getHeight(minElem.node, A, B);

        if (hm > hs) {
            expandM2(elemento.node, pq, elemento.sp, A, B); // sp copiada
        } else {
            expandS(elemento.node, pq, elemento.sp, elemento.upperBound, A, B);
        }
    }

    return 0; //tecnicamente no debiera caer aquí...
}

double symetricNutanon3(MREP2 *A, MREP2 *B) {
    uint32_t max = pow(K, A->maxLevel + 1) - 1;
    //esto esta bien calculado. va del 0 a N-1, siendo N el tamaño de la matriz.
    uint32_t max2 = pow(K, B->maxLevel + 1) - 1;
    //esto esta bien calculado. va del 0 a N-1, siendo N el tamaño de la matriz.

    cuadrante Ra = {0, max, 0, max};
    cuadrante Rb = {0, max2, 0, max2};

    NutaNode sNA, sNB;

    sNA.level = -1;
    sNA.area = Ra;
    sNA.isA = true;
    sNA.posInBitmap = -1;

    sNB.level = -1;
    sNB.area = Rb;
    sNB.isA = false;
    sNB.posInBitmap = -1;

    double lb = minMinDist2(Ra, Rb); //lowerbound
    double ub = maxMaxDist2(Ra, Rb); //upperbound

    //minHeap
    MinPQ spAtoB;
    MinPQ spBtoA;

    MinHeapElement e(sNB, lb);
    MinHeapElement z(sNA, lb);

    spAtoB.push(e);
    spBtoA.push(z);

    //maxHeap
    MaxPQ pq;
    pqElement aux1(sNA, ub, spAtoB);
    pqElement aux2(sNB, ub, spBtoA);

    pq.push(aux1);
    pq.push(aux2);

    while (!pq.empty()) {
        pqElement elemento = pq.top();
        pq.pop();
        //validatePQElement(elemento);

        if (elemento.sp.empty()) continue;

        MinHeapElement minElem = elemento.sp.top();

        if (isPoint(elemento.node, A, B) && isPoint(minElem.node, A, B)) {
            return sqrt(elemento.upperBound);
        }

        unsigned int hm = getHeight(elemento.node, A, B);
        unsigned int hs = getHeight(minElem.node, A, B);

        if (hm > hs) {
            expandM3(elemento.node, pq, elemento.sp, A, B); // sp copiada
        } else {
            expandS(elemento.node, pq, elemento.sp, elemento.upperBound, A, B);
        }
    }

    return 0; //tecnicamente no debiera caer aquí...
}

double directNutanon(MREP2 *A, MREP2 *B) {
    uint32_t max = pow(K, A->maxLevel + 1) - 1;
    //esto esta bien calculado. va del 0 a N-1, siendo N el tamaño de la matriz.
    uint32_t max2 = pow(K, B->maxLevel + 1) - 1;
    //esto esta bien calculado. va del 0 a N-1, siendo N el tamaño de la matriz.

    cuadrante Ra = {0, max, 0, max};
    cuadrante Rb = {0, max2, 0, max2};

    NutaNode sNA, sNB;

    sNA.level = -1;
    sNA.area = Ra;
    sNA.isA = true;
    sNA.posInBitmap = -1;

    sNB.level = -1;
    sNB.area = Rb;
    sNB.isA = false;
    sNB.posInBitmap = -1;

    double lb = minMinDist2(Ra, Rb); //lowerbound
    double ub = maxMaxDist2(Ra, Rb); //upperbound

    //minHeap
    MinPQ spAtoB;
    MinHeapElement e(sNB, lb);
    spAtoB.push(e);

    //maxHeap
    MaxPQ pq;
    pqElement aux1(sNA, ub, spAtoB);
    pq.push(aux1);

    while (!pq.empty()) {
        pqElement elemento = pq.top();
        pq.pop();
        //validatePQElement(elemento);

        if (elemento.sp.empty()) continue;

        MinHeapElement minElem = elemento.sp.top();

        if (isPoint(elemento.node, A, B) && isPoint(minElem.node, A, B)) {
            return sqrt(elemento.upperBound);
        }

        unsigned int hm = getHeight(elemento.node, A, B);
        unsigned int hs = getHeight(minElem.node, A, B);

        if (hm > hs) {
            expandM3(elemento.node, pq, elemento.sp, A, B); // sp copiada
        } else {
            expandS(elemento.node, pq, elemento.sp, elemento.upperBound, A, B);
        }
    }

    return 0; //tecnicamente no debiera caer aquí...

}

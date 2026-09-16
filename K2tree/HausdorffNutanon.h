//
// Created by fernando on 5/11/25.
//

#ifndef HAUSDORFFNUTAV2_H
#define HAUSDORFFNUTAV2_H
#include <queue>
#include <algorithm>
#include <K2tree.h>
#include <limits>

using namespace std;

constexpr double MAX_DOUBLE = std::numeric_limits<double>::max();


// ✅ definición completa (ahora que pqElement ya está definido)
template<class T, class Container, class Compare>
struct ExposedPQ : public std::priority_queue<T, Container, Compare> {
    using Base = std::priority_queue<T, Container, Compare>;
    using Base::c;
    using Base::Base;

    auto begin() { return this->c.begin(); }
    auto end()   { return this->c.end(); }
    auto begin() const { return this->c.begin(); }
    auto end()   const { return this->c.end(); }
};

struct cuadrante {
    uint32_t x1, x2, y1, y2;
    bool operator==(const cuadrante& other) const {
        return x1 == other.x1 &&
               x2 == other.x2 &&
               y1 == other.y1 &&
               y2 == other.y2;
    }
};
struct cuadrante2 {
    uint32_t x, y;
    uint8_t level;
};
struct NutaNode {
    uint8_t level;
    cuadrante area;
    bool isA;
    long int posInBitmap;
};

struct MinHeapElement {
    NutaNode node;
    double lowerBound;
    MinHeapElement(NutaNode n, double lb) : node(n), lowerBound(lb) {}
};

struct MinComparatorNuta {
    bool operator()(const MinHeapElement &a, const MinHeapElement &b) const {
        return a.lowerBound > b.lowerBound;
    }
};

// ✅ Declaración adelantada (forward declaration)

using MinPQ = ExposedPQ<MinHeapElement, std::vector<MinHeapElement>, MinComparatorNuta>;

struct pqElement {
    NutaNode node;
    double upperBound;
    MinPQ sp;  // ✅ ahora reconocido
    pqElement(NutaNode n, double ub, MinPQ s)
        : node(n), upperBound(ub), sp(std::move(s)) {}
};

struct MaxComparatorNuta {
    bool operator()(const pqElement &a, const pqElement &b) const {
        return a.upperBound < b.upperBound;
    }
};



// ✅ definiciones finales
using MaxPQ = std::priority_queue<pqElement, std::vector<pqElement>, MaxComparatorNuta>;
using MinPQ = ExposedPQ<MinHeapElement, std::vector<MinHeapElement>, MinComparatorNuta>;

inline cuadrante getSubArea(cuadrante a, int i) {
    cuadrante resp;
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
inline cuadrante2 getSubArea2(cuadrante2 a, int i, uint32_t ancho) {
    cuadrante2 resp;
    resp.level = a.level+1;
    switch (i) {
        case 0:
            resp.x = a.x;
            resp.y = a.y;
            break;
        case 1:
            resp.x = a.x;
            resp.y = a.y + ancho/2;
            break;
        case 2:
            resp.x = a.x + ancho/2;
            resp.y = a.y;
            break;
        case 3:
            resp.x = a.x + ancho/2;
            resp.y = a.y + ancho/2;
            break;
    }
    return resp;
}


double symetricNutanon(MREP2 *A, MREP2 *B);
double symetricNutanon2(MREP2 *A, MREP2 *B);
double symetricNutanon3(MREP2 *A, MREP2 *B);
double directNutanon(MREP2 *A, MREP2 *B);
double directNutanon95(MREP2 *A, MREP2 *B);
double symetricNutanon3_95(MREP2 *A, MREP2 *B);

#endif //HAUSDORFFNUTAV2_H

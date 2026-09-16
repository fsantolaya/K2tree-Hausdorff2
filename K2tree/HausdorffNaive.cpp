//
// Created by fernando on 5/11/25.
//
#include <HausdorffNaive.h>
#include <stdio.h>
#include <vector>
#include "Util/Point.h"
#include <limits>
#include <cmath>
#include <algorithm>
#include <stdexcept>

using namespace std;

double naiveHDD(std::vector<Point> &p1, std::vector<Point> &p2) {
    double d = 0.0;
    double cmin = 0.0;
    double cmax = 0.0;

    for (size_t i = 0; i < p1.size(); i++) {
        cmin = std::numeric_limits<double>::max();
        for (size_t j = 0; j < p2.size(); j++) {
            d = (p1[i].getX() - p2[j].getX()) * (p1[i].getX() - p2[j].getX()) +
                (p1[i].getY() - p2[j].getY()) * (p1[i].getY() - p2[j].getY());
            if (d < cmin) cmin = d;
        }
        if (cmin > cmax) cmax = cmin;
    }
    return std::sqrt(cmax);
}
double distancia(Point& a, Point& b) {
    double dx = static_cast<double>(a.getX()) - static_cast<double>(b.getX());
    double dy = static_cast<double>(a.getY()) - static_cast<double>(b.getY());
    return std::sqrt(dx * dx + dy * dy);
}
double percentile95(std::vector<double>& values) {
    if (values.empty()) {
        throw std::invalid_argument("No se puede calcular percentil 95 de un vector vacío");
    }
    size_t n = values.size();
    // Índice del percentil 95.
    // Ej: si hay 100 valores, toma posición 94 usando índice base 0.
    size_t index = static_cast<size_t>(std::ceil(0.95 * n)) - 1;
    std::nth_element(values.begin(), values.begin() + index, values.end());
    return values[index];
}
double directedHD95( std::vector<Point>& p1,  std::vector<Point>& p2) {
    std::vector<double> minDistances;
    minDistances.reserve(p1.size());

    for (Point& a : p1) {
        double minDist = std::numeric_limits<double>::max();

        for (Point& b : p2) {
            double d = distancia(a, b);

            if (d < minDist) {
                minDist = d;
            }
        }
        minDistances.push_back(minDist);
    }
    return percentile95(minDistances);
}
double hd95( std::vector<Point>& p1,  std::vector<Point>& p2) {
    if (p1.empty() || p2.empty()) {
        throw std::invalid_argument("Los conjuntos de puntos no pueden estar vacíos");
    }
    double h1 = directedHD95(p1, p2);
    double h2 = directedHD95(p2, p1);

    return std::max(h1, h2);
}
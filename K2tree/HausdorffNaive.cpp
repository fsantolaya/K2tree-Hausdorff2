//
// Created by fernando on 5/11/25.
//
#include <HausdorffNaive.h>
#include <stdio.h>
#include <vector>
#include "Util/Point.h"
#include <limits>
#include <cmath>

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
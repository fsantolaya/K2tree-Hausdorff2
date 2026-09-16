//
// Created by Fernando Santolaya on 29-08-24.
//

#ifndef TESIS_RYU_KAMATA_H
#define TESIS_RYU_KAMATA_H
#include <Util/Point.h>
#include <vector>

double symKamata(const std::vector<Point> &A, const std::vector<Point> &B, int lambda);
double directKamata(const std::vector<Point> &A, const std::vector<Point> &B, int lambda);
#endif //TESIS_RYU_KAMATA_H

//
// Created by fernando on 5/11/25.
//

#ifndef HAUSDORFFNAIVE_H
#define HAUSDORFFNAIVE_H

#include <vector>
#include "Util/Point.h"


using namespace std;

double naiveHDD( std::vector<Point>& p1,  std::vector<Point>& p2);
double hd95( std::vector<Point>& p1,  std::vector<Point>& p2);
double directedHD95( std::vector<Point>& p1,  std::vector<Point>& p2);
#endif //HAUSDORFFNAIVE_H

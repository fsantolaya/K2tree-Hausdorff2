//
// Created by fernando on 5/11/25.
//
#include <Util/Point.h>
#include <vector>
#include <cstdint>
#include <limits>
#include <cmath>
#include <cmath>

using namespace std;

double symHausdorffDistTaha2(vector<Point> &Er, vector<Point> &Br) {
    double cmax = 0.0, cmin, d;
    uint64_t largoEr = Er.size();
    uint64_t largoBr = Br.size();

    for (uint64_t i = 0; i < largoEr; i++) {
        cmin = std::numeric_limits<double>::max();
        for (uint64_t j = 0; j < largoBr; j++) {
            d = (double) (Er[i].getX() - Br[j].getX()) * (Er[i].getX() - Br[j].getX()) +
                (double) (Er[i].getY() - Br[j].getY()) * (Er[i].getY() - Br[j].getY());
            if (d < cmin) cmin = d;
            if (d <= cmax) break; // Early break
        }
        if (cmin > cmax) cmax = cmin;
    }
    //cmax comienza en el valor que quedo de A->B, asi se usa como filtro..
    for (uint64_t j = 0; j < largoBr; j++) {
        cmin = std::numeric_limits<double>::max();
        for (uint64_t i = 0; i < largoEr; i++) {
            d = (double) (Er[i].getX() - Br[j].getX()) * (Er[i].getX() - Br[j].getX()) +
                (double) (Er[i].getY() - Br[j].getY()) * (Er[i].getY() - Br[j].getY());
            if (d < cmin) cmin = d;
            if (d <= cmax) break; // Early break
        }
        if (cmin > cmax) cmax = cmin;
    }
    return sqrt(cmax);
}

//*************************TAHA ALGORITHM******************************************************************
double hausdorffDistTaha2(vector<Point> &Er, vector<Point> &Br) {
    double cmax = 0.0, cmin, d;
    int largoEr = Er.size();

    for (int i = 0; i < largoEr; i++) {
        cmin = std::numeric_limits<double>::max();
        for (int j = 0; j < largoEr; j++) {
            d = (Er[i].getX() - Br[j].getX()) * (Er[i].getX() - Br[j].getX()) +
                (Er[i].getY() - Br[j].getY()) * (Er[i].getY() - Br[j].getY());
            if (d < cmin) cmin = d;
            if (d <= cmax) break; // Early break
        }
        if (cmin > cmax) cmax = cmin;
    }
    return sqrt(cmax);
}

//
// Created by fernando on 5/11/25.
//

#ifndef HAUSDORFFHDK3_H
#define HAUSDORFFHDK3_H

#include <common.h>


struct maxHeapComparatorHD {
    bool operator()(ElementQueue i, ElementQueue j) {
        return i.distancia < j.distancia;
    }
};

double hausdorffDistHDK3MaxHeapv2(MREP2 * A, MREP2 * B);
/* AGREGADOS POR FERNANDO SANTOLAYA PARA EXPERIMENTOS */

int getHeapMaxElementsHDK();
int getHeapExitElementsHDK();
#endif //HAUSDORFFHDK3_H

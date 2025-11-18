//
// Created by fernando on 5/11/25.
//

#ifndef HAUSDORFFROMERO_H
#define HAUSDORFFROMERO_H

#include "K2tree.h"
#include <common.h>

typedef struct sElementQueueSHD {
    long int sTree;
    SpatialArea area;
    char direccion;
    double priority; //la distancia...
} ElementQueueSHD;

struct maxHeapComparatorSHD {
    bool operator()(ElementQueueSHD i, ElementQueueSHD j) {
        return i.priority < j.priority;
    }
};

typedef struct sHdQueue {
    PriorityQueue pPila;
    ElementQueue element;
    int bandera;
} HdQueue;

struct minHeapComparatorSHD {
    bool operator()(ElementQueueSHD i, ElementQueueSHD j) {
        return i.priority > j.priority;
    }
};

double symmetricHausdorffDistance2D(MREP2 *A, MREP2 *B);

int getHeapMaxElementsR();
int getHeapExitElementsR();

#endif //HAUSDORFFROMERO_H


// Created by fernando Santolaya on 05-07-24.
/* Based on paper:
 * Ryu, J., & Kamata, S. I. (2021).
 * An efficient computational algorithm for Hausdorff distance based on
 * points-ruling-out and systematic random sampling.
 * Pattern Recognition, 114, artículo 107857.
 */


#include <vector>
#include <limits>
#include <algorithm>
#include <cmath>
#include "Util/utils.h"
#include "Util/Point.h"
#include "ryu-kamata.h"


using namespace std;

#include <vector>
#include <limits>
#include <algorithm>
#include <cmath>
#include "Util/utils.h"
#include <Util/Point.h>
#include "ryu-kamata.h"

using namespace std;

double distanceKm(Point p1, Point p2) {
    return sqrt(pow(p1.getX() - p2.getX(), 2) + pow(p1.getY() - p2.getY(), 2));
}

void tmdc(const std::vector<Point> &A, const std::vector<Point> &B, vector<double> &U, vector<double> &V, double &cmax, int lambda) {
    int delta = B.size() / static_cast<double>(lambda); // Adjust delta based on lambda (λ) parameter
    int osp = generarNumeroAleatorio(0, delta); // Generate random starting point within δ - 1 range
    int isp = A.size() / 2;
    double dist = 0.0;
    for (int x = osp; x < B.size(); x += delta) {
        double cmin = numeric_limits<double>::infinity();
        double dist1 = numeric_limits<double>::infinity();
        double dist2 = numeric_limits<double>::infinity();

        for (int y = isp - 1, z = isp; y > 0 || z < A.size(); y--, z++) {
            if (y >= 0) {
                dist1 = distanceKm(B[x], A[y]);
                if (dist1 < U[y]) {
                    U[y] = dist1;
                }
            }

            if (z < A.size()) {
                dist2 = distanceKm(B[x], A[z]);
                if (dist2 < U[z]) {
                    U[z] = dist2;
                }
            }

            dist = min(dist1, dist2);
            if (dist < V[x]) {
                V[x] = dist;
            }
            cmin = min(dist, cmin);
            if (cmin <= cmax) {
                isp = dist1 < dist2 ? y : z;
                break;
            }
        }

        if (cmin > cmax) {
            cmax = cmin;
        }
    }
}

std::vector<Point> rulingOut(const std::vector<Point> &S, const std::vector<double> &W, double cmax) {
    std::vector<Point> Sro;
    for (size_t i = 0; i < S.size(); i++) {
        if (W[i] > cmax) {
            Sro.push_back(S[i]);
        }
    }
    return Sro;
}

double directedHD(const vector<Point> &A, const vector<Point> &B, vector<double> &U, vector<double> &V) {
    double cmax = 0;
    int isp = B.size() / 2;

    vector<Point> Aro = rulingOut(A, U, cmax); // Perform rulingout step

    for (int x = 0; x < Aro.size(); x++) {
        double cmin = numeric_limits<double>::max();
        double dist1 = numeric_limits<double>::max();
        double dist2 = numeric_limits<double>::max();

        for (int y = isp - 1, z = isp; y > 0 || z < B.size(); y--, z++) {
          /*  if (y < 0) {
                std::cout << "ERROR: y NEGATIVO EN KAMATA: y=" << y
                          << ", z=" << z
                          << ", Bsize=" << B.size() << "\n";
            }*/
            if (y >= 0) {
                dist1 = distanceKm(Aro[x], B[y]);
                if (dist1 < V[y]) {
                    V[y] = dist1;
                }
            }
            if (z < B.size()) {
                dist2 = distanceKm(Aro[x], B[z]);
                if (dist2 < V[z]) {
                    V[z] = dist2;
                }
            }
            cmin = min(min(dist1, dist2), cmin);
            if (cmin <= cmax) {
                isp = dist1 < dist2 ? y : z;
                break;
            }
        }

        if (cmin > cmax) {
            cmax = cmin;
        }
    }
    return cmax; // Return cmax and updated V
}

// Cambia la firma para devolver solo cmax (opcional) o deja pair si no quieres refactorizar.
// Aquí devuelvo double (cmax) y uso V por referencia.
/*
double directedHD(const vector<Point> &A, const vector<Point> &B, vector<double> &U, vector<double> &V) {
    double cmax = 0;
    const int n = (int)B.size();
    int isp = n / 2;

    vector<Point> Aro = rulingOut(A, U, cmax); // Perform ruling-out step

    for (int x = 0; x < (int)Aro.size(); x++) {
        double cmin = numeric_limits<double>::max();
        // initialize distances as large
        double dist1 = numeric_limits<double>::max();
        double dist2 = numeric_limits<double>::max();

        int y = isp - 1;
        int z = isp;

        // Mientras haya al menos un lado válido
        while ((y >= 0) || (z < n)) {
            // calcular y si y está en rango
            if (y < 0) {
                std::cout << "ERROR: y NEGATIVO EN KAMATA: y=" << y
                          << ", z=" << z
                          << ", Bsize=" << B.size() << "\n";
            }
            if (y >= 0) {
                dist1 = distanceKm(Aro[x], B[y]);
                if (dist1 < V[y]) V[y] = dist1;
            } else {
                dist1 = numeric_limits<double>::max();
            }

            // calcular z si z está en rango
            if (z < n) {
                dist2 = distanceKm(Aro[x], B[z]);
                if (dist2 < V[z]) V[z] = dist2;
            } else {
                dist2 = numeric_limits<double>::max();
            }

            cmin = min({cmin, dist1, dist2});

            if (cmin <= cmax) {
                // Elegir isp válido: preferir índice que realmente esté en rango
                if (dist1 < dist2) {
                    if (y >= 0) isp = y;
                    else isp = min(n - 1, z); // si y no es válido, usar z (asegurar rango)
                } else {
                    if (z < n) isp = z;
                    else isp = max(0, y); // si z no es válido, usar y
                }
                break;
            }

            // Mover punteros solo si estaban en rango (evitamos que y siga bajando indefinidamente)
            if (y >= 0) --y;
            if (z < n) ++z;
        } // end while

        // actualizar cmax
        if (cmin > cmax) cmax = cmin;
    } // end for x

    return cmax;
}*/

double directKamata(const vector<Point> &A, const vector<Point> &B, int lambda){
    double cmax = 0;
    std::vector<double> U(A.size(), numeric_limits<double>::infinity()); //lista de minimos temporales de A
    std::vector<double> V(B.size(), numeric_limits<double>::infinity()); //lista de minimos temporales de B
    tmdc(A, B, U, V, cmax, lambda);

    auto A_B = directedHD(A, B, U, V);
    return A_B;
}

double symKamata(const vector<Point> &A, const vector<Point> &B, int lambda) {

    double cmax = 0;
    std::vector<double> U(A.size(), numeric_limits<double>::infinity()); //lista de minimos temporales de A
    std::vector<double> V(B.size(), numeric_limits<double>::infinity()); //lista de minimos temporales de B
    tmdc(A, B, U, V, cmax, lambda);

    auto A_B = directedHD(A, B, U, V);
    auto B_A = directedHD(B, A, U, V);

    return  max(A_B, B_A);
}
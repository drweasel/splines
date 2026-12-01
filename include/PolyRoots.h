#pragma once
#include <complex>

/**
        Algorithmus zur Bestimmung der (komplexen) Nullstellen für Polynome
   zweiten Grades.

        @param coeffs drei Koeffizienten; beginnend mit höchsten Grad
        @param roots zwei gefundene (komplexe) Nullstellen des Polynoms
        @return true bei richtiger Bedienung
 */
bool
Roots2(
  std::complex< double > const coeff[3], // 3
  std::complex< double > roots[2] // 2
);

/**
        Algorithmus zur Bestimmung der (komplexen) Nullstellen für Polynome
   dritten Grades.

        @param coeffs vier Koeffizienten; beginnend mit höchsten Grad
        @param roots drei gefundene (komplexe) Nullstellen des Polynoms
        @param only_one auf true setzen falls nur eine Ns. benötigt wird
        @return true bei richtiger Bedienung
 */
bool
Roots3(
  std::complex< double > const coeff[4], // 4
  std::complex< double > roots[3], // 3
  bool only_one = false);

/**
        Algorithmus zur Bestimmung der (komplexen) Nullstellen für Polynome
   vierten Grades.

        @param coeffs fünf Koeffizienten; beginnend mit höchsten Grad
        @param roots vier gefundene (komplexe) Nullstellen des Polynoms
        @return true bei richtiger Bedienung
 */
bool
Roots4(
  std::complex< double > const coeff[5], // 5
  std::complex< double > roots[4] // 4
);

// vim: fenc=utf-8 et:

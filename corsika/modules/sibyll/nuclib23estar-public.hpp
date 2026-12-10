#pragma once

#include <nuclib-types.hpp>

struct sibyll23estar_nuclib {
  static CNUCMS* const cnucms_;
  static CNUCSIGNUC* const cnucsignuc_;
  static FRAGMENTS* const fragments_;

  // subroutine to initiate nuclib
  static void (*const nuc_nuc_ini_)();

  // subroutine to sample nuclear interaction structure
  static void (*const int_nuc_)(const int&, const int&, const double&, const double&);

  // subroutine to sample nuclear fragments
  static void (*const fragm_)(const int&, const int&, const int&, const double&, int&,
                              int*);

  static void (*const signuc_)(const int&, const double&, double&);

  static void (*const signuc2_)(const int&, const int&, const double&, double&);

  static void (*const sigma_mc_)(const int&, const int&, const double&, const double&,
                                 const int&, double&, double&, double&, double&);
};

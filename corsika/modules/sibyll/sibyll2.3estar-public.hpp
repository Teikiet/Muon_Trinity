#pragma once

#include <functional>
#include <sibyll2.3-types.hpp>

struct sibyll23estar {
  static S_PLIST* const s_plist_;
  static S_CHIST* const s_chist_;
  static S_CSYDEC* const s_csydec_;
  static S_PLIST1* const s_plist1_;
  static S_CHP* const s_chp_;
  static S_MASS1* const s_mass1_;
  static S_CNAM* const s_cnam_;
  static S_DEBUG* const s_debug_;

  static void (*const sibyll_)(const int&, const int&, const double&);
  static void (*const sibyll_ini_)();
  static void (*const decsib_)();
  static void (*const sib_list_)(int&);
  static void (*const decpar_sib_)(const int&, const double*, int&, int*, double*);
  static void (*const sib_sigma_hnuc_)(const int&, const int&, const double&, double&,
                                       double&, double&);
  static void (*const sib_sigma_hp_)(const int&, const double&, double&, double&, double&,
                                     double*, double&, double&);

  static void (*const set_rng_function)(std::function<void(double*, std::size_t)>);

  static int (*const get_nwounded)();
  static double (*const get_sibyll_mass2)(int&);
};

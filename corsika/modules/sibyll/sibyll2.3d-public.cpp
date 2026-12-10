#include <functional>

#include "sibyll2.3-types.hpp"
#include "sibyll2.3-private.hpp"
#include "sibyll2.3d-public.hpp"

S_PLIST* const sibyll23d::s_plist_ = &::s_plist_;
S_CHIST* const sibyll23d::s_chist_ = &::s_chist_;
S_CSYDEC* const sibyll23d::s_csydec_ = &::s_csydec_;
S_PLIST1* const sibyll23d::s_plist1_ = &::s_plist1_;
S_CHP* const sibyll23d::s_chp_ = &::s_chp_;
S_MASS1* const sibyll23d::s_mass1_ = &::s_mass1_;
S_CNAM* const sibyll23d::s_cnam_ = &::s_cnam_;
S_DEBUG* const sibyll23d::s_debug_ = &::s_debug_;

void (*const sibyll23d::sibyll_)(const int&, const int&, const double&) = &::sibyll_;
void (*const sibyll23d::sibyll_ini_)() = &::sibyll_ini_;
void (*const sibyll23d::decsib_)() = &::decsib_;
void (*const sibyll23d::sib_list_)(int&) = &::sib_list_;
void (*const sibyll23d::decpar_sib_)(const int&, const double*, int&, int*,
                                     double*) = &::decpar_sib_;
void (*const sibyll23d::sib_sigma_hnuc_)(const int&, const int&, const double&, double&,
                                         double&, double&) = &::sib_sigma_hnuc_;
void (*const sibyll23d::sib_sigma_hp_)(const int&, const double&, double&, double&,
                                       double&, double*, double&,
                                       double&) = &::sib_sigma_hp_;

void (*const sibyll23d::set_rng_function)(std::function<void(double*, std::size_t)>) =
    &::sibyll::set_rng_function;

int (*const sibyll23d::get_nwounded)() = &::get_nwounded;
double (*const sibyll23d::get_sibyll_mass2)(int&) = &::get_sibyll_mass2;

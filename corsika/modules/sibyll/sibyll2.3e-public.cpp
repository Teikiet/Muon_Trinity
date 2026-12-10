#include <functional>

#include "sibyll2.3-types.hpp"
#include "sibyll2.3-private.hpp"
#include "sibyll2.3e-public.hpp"

S_PLIST* const sibyll23e::s_plist_ = &::s_plist_;
S_CHIST* const sibyll23e::s_chist_ = &::s_chist_;
S_CSYDEC* const sibyll23e::s_csydec_ = &::s_csydec_;
S_PLIST1* const sibyll23e::s_plist1_ = &::s_plist1_;
S_CHP* const sibyll23e::s_chp_ = &::s_chp_;
S_MASS1* const sibyll23e::s_mass1_ = &::s_mass1_;
S_CNAM* const sibyll23e::s_cnam_ = &::s_cnam_;
S_DEBUG* const sibyll23e::s_debug_ = &::s_debug_;

void (*const sibyll23e::sibyll_)(const int&, const int&, const double&) = &::sibyll_;
void (*const sibyll23e::sibyll_ini_)() = &::sibyll_ini_;
void (*const sibyll23e::decsib_)() = &::decsib_;
void (*const sibyll23e::sib_list_)(int&) = &::sib_list_;
void (*const sibyll23e::decpar_sib_)(const int&, const double*, int&, int*,
                                     double*) = &::decpar_;
void (*const sibyll23e::sib_sigma_hnuc_)(const int&, const int&, const double&, double&,
                                         double&, double&) = &::sib_sigma_hnuc_;
void (*const sibyll23e::sib_sigma_hp_)(const int&, const double&, double&, double&,
                                       double&, double*, double&,
                                       double&) = &::sib_sigma_hp_;

void (*const sibyll23e::set_rng_function)(std::function<void(double*, std::size_t)>) =
    &::sibyll::set_rng_function;

int (*const sibyll23e::get_nwounded)() = &::get_nwounded;
double (*const sibyll23e::get_sibyll_mass2)(int&) = &::get_sibyll_mass2;

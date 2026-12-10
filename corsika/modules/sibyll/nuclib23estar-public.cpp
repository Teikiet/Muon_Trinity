#include "nuclib-types.hpp"
#include "nuclib-private.hpp"
#include "nuclib23estar-public.hpp"

CNUCMS* const sibyll23estar_nuclib::cnucms_ = &::cnucms_;
CNUCSIGNUC* const sibyll23estar_nuclib::cnucsignuc_ = &::cnucsignuc_;
FRAGMENTS* const sibyll23estar_nuclib::fragments_ = &::fragments_;

// subroutine to initiate nuclib
void (*const sibyll23estar_nuclib::nuc_nuc_ini_)() = &::nuc_nuc_ini_;

// subroutine to sample nuclear interaction structure
void (*const sibyll23estar_nuclib::int_nuc_)(const int&, const int&, const double&,
                                             const double&) = &::int_nuc_;

// subroutine to sample nuclear fragments
void (*const sibyll23estar_nuclib::fragm_)(const int&, const int&, const int&,
                                           const double&, int&, int*) = &::fragm_;

void (*const sibyll23estar_nuclib::signuc_)(const int&, const double&,
                                            double&) = &::signuc_;

void (*const sibyll23estar_nuclib::signuc2_)(const int&, const int&, const double&,
                                             double&) = &::signuc2_;

void (*const sibyll23estar_nuclib::sigma_mc_)(const int&, const int&, const double&,
                                              const double&, const int&, double&, double&,
                                              double&, double&) = &::sigma_mc_;

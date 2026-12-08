#pragma once
#include <array>
#include <limits>
#include <RtypesCore.h>
class TH1D;
class TCanvas;
struct FitResult;
namespace ana_helper {
struct DcTdcFitOptions {
    double lower = std::numeric_limits<double>::quiet_NaN();
    double upper = std::numeric_limits<double>::quiet_NaN();
    std::array<double, 4> initial{{std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()}};
    bool range_override = false;
    bool initial_override = false;
};
FitResult dc_tdc_fit(TH1D *h, TCanvas *c, Int_t n_c, const DcTdcFitOptions *options);
}

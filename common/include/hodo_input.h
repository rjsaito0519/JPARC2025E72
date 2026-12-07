#ifndef HODO_INPUT_H
#define HODO_INPUT_H

#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include <TString.h>
#include <TFile.h>
#include <TObjString.h>

#include "config.h"

namespace hodo_input {
// Explicit output identity for merged Hodo input; retain event run numbers.
inline Int_t
output_run_number(Int_t input_run)
{
    const char* value = std::getenv("E72_CALIB_OUTPUT_RUN");
    if (!value) return input_run;
    if (!*value)
        throw std::runtime_error("Empty E72_CALIB_OUTPUT_RUN");
    for (const char* p = value; *p; ++p)
        if (*p < '0' || *p > '9')
            throw std::runtime_error("Invalid E72_CALIB_OUTPUT_RUN");
    errno = 0;
    char* end = nullptr;
    const long run = std::strtol(value, &end, 10);
    if (errno == ERANGE || !end || *end || run <= 0 || run > INT_MAX)
        throw std::runtime_error("E72_CALIB_OUTPUT_RUN is outside the valid run range");
    return static_cast<Int_t>(run);
}

//_____________________________________________________________________________
inline bool
all_histograms()
{
    const char* selection = std::getenv("E72_CALIB_HIST_SELECTION");
    if (!selection || !*selection) return false;
    if (std::string(selection) != "All")
        throw std::runtime_error("Unsupported calibration histogram selection");
    return true;
}

//_____________________________________________________________________________
inline TString
histogram_suffix(
    const TString& parameter_suffix
)
{
    return all_histograms() ? TString("") : "_" + parameter_suffix;
}

//_____________________________________________________________________________
inline void
configure_phc(
    Config& settings
)
{
    const char* range = std::getenv("E72_CALIB_PHC_TIME_WINDOW");
    if (!all_histograms() || !range || !*range) return;
    std::istringstream values(range);
    double lower, upper;
    std::string extra;
    if (!(values >> lower >> upper) || (values >> extra)
        || !std::isfinite(lower) || !std::isfinite(upper) || lower >= upper)
        throw std::runtime_error("Invalid calibration PHC time window");
    settings.phc_time_window[settings.detector.Data()] = {lower, upper};
}
//_____________________________________________________________________________
inline std::pair<double, double>
t0_window()
{
    const char* range = std::getenv("E72_CALIB_T0_TIME_WINDOW");
    if (!range || !*range)
        throw std::runtime_error("All T0 requires an explicit raw-time fit window");
    std::istringstream values(range);
    double lower, upper;
    std::string extra;
    if (!(values >> lower >> upper) || (values >> extra)
        || !std::isfinite(lower) || !std::isfinite(upper) || lower >= upper)
        throw std::runtime_error("Invalid calibration T0 time window");
    return {lower, upper};
}

//_____________________________________________________________________________
inline void
write_metadata(
    TFile* output,
    const TString& parameter_suffix
)
{
    if (!all_histograms()) return;
    output->cd();
    TObjString("All").Write("calib_input_selection");
    TObjString(parameter_suffix).Write("calib_parameter_particle");
}

}
#endif

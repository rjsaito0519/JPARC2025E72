#ifndef FIT_UNCERTAINTY_H
#define FIT_UNCERTAINTY_H
#include <cmath>
#include <string>
#include <vector>
#include <TTree.h>
#include "config.h"

namespace ana_helper {
// Additive metadata: legacy adc_p1_err remains a scalar uncertainty. A NaN
// denotes unknown uncertainty, independently of the usable center's fit_valid.
struct CenterErrorColumns {
    std::vector<int> valid;
    std::vector<std::string> method;
    std::vector<double> lower, upper, confidence;
    void branch(TTree* tree, const std::string& prefix) {
        tree->Branch((prefix+"_err_valid").c_str(), &valid);
        tree->Branch((prefix+"_err_method").c_str(), &method);
        tree->Branch((prefix+"_ci_lower").c_str(), &lower);
        tree->Branch((prefix+"_ci_upper").c_str(), &upper);
        tree->Branch((prefix+"_ci_confidence").c_str(), &confidence);
    }
    void clear() {
        valid.clear(); method.clear(); lower.clear(); upper.clear(); confidence.clear();
    }
    void append(const FitResult& result, std::size_t index) {
        valid.push_back(result.fit_valid && result.center_error_valid
                        && index < result.err.size() && std::isfinite(result.err[index]));
        method.push_back(result.center_error_method);
        lower.push_back(result.center_ci_lower);
        upper.push_back(result.center_ci_upper);
        confidence.push_back(result.center_ci_confidence);
    }
};
}
#endif

/* Checks setParameter() of the NPSMEFTd6General family against getModelParam().
 *
 * For each class, every entry of its ModelParamMap (parameter name -> member, filled in the
 * constructors independently of setParameter()) is set to a distinct value with setParameter()
 * and read back with getModelParam(). A value that does not come back is a parameter that
 * setParameter() does not set, or sets in the wrong member.
 *
 * AlsM and MAls are skipped: setParameter("AlsMz") and setParameter("Mz") also set them.
 *
 * Built with -DHEPFIT_BUILD_MODEL_TESTS=ON; run with ctest or directly.
 */

#include "NPSMEFTd6General.h"
#include "NPSMEFTd6MFP.h"
#include "NPSMEFTd6MFV.h"
#include "NPSMEFTd6U2.h"
#include "NPSMEFTd6U2qU1le.h"
#include "NPSMEFTd6U3.h"
#include "NPSMEFTd6flavchain.h"
#include "NPd6SILH.h"
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace {

template <class M> struct Open : M {
    using M::setParameter;

    std::vector<std::string> parameterNames() const
    {
        std::vector<std::string> names;
        for (const auto& p : this->ModelParamMap)
            names.push_back(p.first);
        return names;
    }
};

/* Returns the number of parameters that do not read back the value set. */
template <class M> int check(const std::string& cls)
{
    static const std::set<std::string> skipped = {"AlsM", "MAls"};
    std::unique_ptr<Open<M> > model(new Open<M>());
    std::vector<std::string> names;
    for (const std::string& n : model->parameterNames())
        if (!skipped.count(n))
            names.push_back(n);

    std::vector<double> values(names.size());
    for (size_t k = 0; k < names.size(); ++k) {
        values[k] = 1e-3 * (k + 1);
        model->setParameter(names[k], values[k]);
    }
    int failures = 0;
    for (size_t k = 0; k < names.size(); ++k) {
        const double read = model->getModelParam(names[k]);
        if (read != values[k] && ++failures <= 20)
            std::cout << "  " << cls << ": " << names[k] << " set to " << values[k] << ", read " << read << std::endl;
    }
    std::cout << cls << ": " << names.size() << " parameters, " << failures << " failures" << std::endl;
    return failures;
}

}

int main()
{
    const int failures = check<NPSMEFTd6General>("NPSMEFTd6General")
            + check<NPSMEFTd6U2>("NPSMEFTd6U2")
            + check<NPSMEFTd6MFP>("NPSMEFTd6MFP")
            + check<NPSMEFTd6MFV>("NPSMEFTd6MFV")
            + check<NPSMEFTd6U2qU1le>("NPSMEFTd6U2qU1le")
            + check<NPSMEFTd6U3>("NPSMEFTd6U3")
            + check<NPSMEFTd6flavchain>("NPSMEFTd6flavchain")
            + check<NPd6SILH>("NPd6SILH");
    std::cout << (failures ? "FAILED" : "OK") << std::endl;
    return failures ? 1 : 0;
}

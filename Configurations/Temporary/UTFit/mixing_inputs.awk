# Rewrite a copy of the Winter27 UTfit inputs. Reuse the original measurement
# and give the observable for the derived bag the original Gaussian density.
BEGIN {
    if (dms) select_input("BBs1", "Dms", cmfv ? "CMFV_DMs" : "DMs")
    if (dmd) select_input("BBsoBBd", "Dmd", cmfv ? "CMFV_DMd" : "DMd")
    if (eps) select_input("BK1", "EpsilonK", "EpsilonK")
}

function select_input(bag, obs, name) {
    bags[++n] = bag
    coordinate[bag] = name
    measurement[obs] = bag
}

$1 == "ModelParameter" && ($2 in coordinate) {
    if (++inputs[$2] != 1 || NF != 5 || $4 + 0 <= 0 || $5 != 0) bad = 1
    mean[$2] = $3
    sigma[$2] = $4
    sub(/[[:space:]]+[^[:space:]]+[[:space:]]+[^[:space:]]+[[:space:]]*$/, "   0.   0.")
}
$1 == "Observable" && ($2 in measurement) {
    bag = measurement[$2]
    if (++observations[bag] != 1 || $7 != "MCMC" || $8 != "weight" || $10 + 0 <= 0 || $11 != 0) bad = 1
    center[bag] = $9
    half[bag] = 50 * $10
}
$1 == "Observable" && ($2 in coordinate) {
    if (++weights[$2] != 1 || $3 != $2 || !($2 in mean) || $7 != "noMCMC" || $8 != "noweight") bad = 1
    sub(/noMCMC[[:space:]]+noweight.*/, "MCMC weight " mean[$2] "  " sigma[$2] "  0.")
}
{ print }

END {
    for (i = 1; i <= n; ++i) {
        bag = bags[i]
        if (bad || !inputs[bag] || !weights[bag] || !observations[bag]) {
            print "Expected one Gaussian bag input, derived observable and mixing measurement in UTfit.conf" > "/dev/stderr"
            exit 1
        }
    }
    for (i = 1; i <= n; ++i) {
        bag = bags[i]
        name = coordinate[bag]
        prior = sprintf("0.  %.15g", half[bag])
        if (signed && name != "EpsilonK") {
            # Include both branches but keep the measurement as the starting point.
            limit = center[bag] + half[bag]
            prior = sprintf("flat_intervals  %.15g  %.15g", -limit, limit)
        }
        fields = sprintf("ModelFlag       %sParametrization true\nModelParameter  %sTh  %s  %s",
                         name, name, center[bag], prior)
        if (cmfv) print fields >> "CMFV.conf"
        else print fields
    }
}

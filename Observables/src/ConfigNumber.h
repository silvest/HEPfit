/*
 * Copyright (C) 2026 HEPfit Collaboration
 *
 *
 * For the licensing terms see doc/COPYING.
 */

#ifndef CONFIGNUMBER_H
#define CONFIGNUMBER_H

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>

/**
 * @brief Convert a number read from a configuration file, rejecting malformed input.
 * @details Unlike atof(), which stops at the first character it cannot use and returns 0 for
 * a word, the whole token must be a finite number: "0.96e5-10" or "1.2.3" are errors instead of
 * 0.96e5 and 1.2. Trailing white space (e.g. the carriage return of a file with DOS line
 * endings) is accepted.
 * @param[in] token the text of the number
 * @param[in] what what the number is, for the error message (e.g. "the central value of Dmd")
 * @param[in] where the file (and line) it comes from, for the error message
 * @return the value of the number
 */
inline double parseConfigNumber(const std::string& token, const std::string& what, const std::string& where)
{
    const char* begin = token.c_str();
    char* end = NULL;
    const double value = std::strtod(begin, &end);
    while (end != begin && *end != '\0' && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (end == begin || *end != '\0' || !std::isfinite(value))
        throw std::runtime_error("ERROR: '" + token + "' is not a valid number for " + what + " in " + where + ".\n");
    return value;
}

#endif /* CONFIGNUMBER_H */

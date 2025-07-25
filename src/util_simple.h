#ifndef UTIL_SIMPLE_H_
#define UTIL_SIMPLE_H_
#include "base_simple.h"
#include <string>
#include <vector>

// Utility functions that don't require GMP
namespace linopt {

// Count number of elements in a file
std::size_t countElements(const std::string& filename);

// Count number of rows in a file
std::size_t countRows(const std::string& filename);

// Count number of columns in a file
std::size_t countColumns(const std::string& filename);

// Check if a file exists
bool fileExists(const std::string& filename);

// Convert string to number
template<typename T>
T stringToNumber(const std::string& str) {
    std::istringstream iss(str);
    T value;
    iss >> value;
    return value;
}

// Convert number to string
template<typename T>
std::string numberToString(T value) {
    std::ostringstream oss;
    oss << value;
    return oss.str();
}

// Split string by delimiter
std::vector<std::string> splitString(const std::string& str, char delimiter);

// Trim whitespace from string
std::string trimString(const std::string& str);

} // namespace linopt

#endif 
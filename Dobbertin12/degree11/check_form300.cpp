// Ten-bit quartics of weight 300 with fourth part the divided square.
// This is the program of check_form292.cpp at total 300, with first sections through
// weight 66, the four normal forms of sections292.cpp, and the list model300.hpp.
// See form300.md. With -DDISCOVER no model file is read.
// Compile with g++ -std=c++17 -O3 beside check_form292.cpp and sections292.cpp.
// Keep assertions enabled.
#ifndef CAP292
#define CAP292 300
#endif
#define SECTION_LIGHT 66
#define SECTION_FORMS 4
#define MODEL_HEADER292 "model300.hpp"
#define NCL292 NCL300
#define B292 B300
#define q292 q300
#define EXPECTED_SETS292 EXPECTED_SETS300
#define EXPECTED_SCANS292 EXPECTED_SCANS300
#include "check_form292.cpp"

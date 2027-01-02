// Regression for the program at 300: cutoff 66 and the four normal forms of
// sections292.cpp, run at total 296 without a model file. The classes found must be
// exactly those of model296.hpp, which were obtained with cutoff 62 and three forms.
// See form300.md. Compile with g++ -std=c++17 -O3 beside check_form292.cpp.
// Keep assertions enabled.
#define CAP292 296
#define SECTION_LIGHT 66
#define SECTION_FORMS 4
#define DISCOVER
#define COMPARE292
#define MODEL_HEADER292 "model296.hpp"
#define NCL292 NCL296
#define B292 B296
#define q292 q296
#include "check_form292.cpp"

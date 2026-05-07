//clang++ -dynamiclib randnum.cpp -o librandnum.dylib  
#include <cstdlib>
#include <math.h>
#include <ctime> 

extern "C" {
    void init_random() {
        srand(time(NULL));
        //srand(123);
    }

    float randnum() {
        const float rRandMax = 1. / (float)RAND_MAX;
        float u = rRandMax * (float)rand();
        return u;
    }

    float length(float re, float im) {
        return sqrt(re*re + im*im);
    }
}
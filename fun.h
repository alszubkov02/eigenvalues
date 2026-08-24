#include <iostream>
#include <stdio.h>
#include <cstring>
#include <cstdlib>
#include <sstream>
#include <fstream>
#include <limits>  
#include <stdexcept>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <ctime>


using namespace std;
int read (double* a, int n, const char* name);
void init_a (double* a, int n, int s);
double f (int, int, int, int);
void print_matrix (double*, int, int);
void to_tridiagonal (double* A, int n, double eps, int &its);
double norm (double *A, int n);
double norm1 (double *A, int n);
double norm2 (double *A, int n);
void choleski (double* A, int n, double eps,double *val, int &its);
double A_k (double *A, int n, double eps, int k, int &its);
bool is_symmetric (double *A, int n, double eps);

double f (int s, int n, int i, int j);



#include "fun.h"
#include <fenv.h>

void check_fp_exceptions() {
    if (fetestexcept(FE_OVERFLOW)) {
        printf("Floating point overflow detected\n");
    }
    if (fetestexcept(FE_UNDERFLOW)) {
        printf("Floating point underflow detected\n");
    }
    if (fetestexcept(FE_INVALID)) {
        printf("Invalid floating point operation detected\n");
    }
    if (fetestexcept(FE_DIVBYZERO)) {
        printf("Division by zero detected\n");
    }
}

int main(int argc, char* argv[])
{
  feenableexcept(FE_OVERFLOW | FE_UNDERFLOW | FE_INVALID | FE_DIVBYZERO);
  (void)argc;
  int n,m,k;
  double eps;
  const char* filename = nullptr;

  if (sscanf (argv[1], "%d", &n) != 1 || n < 0)
      { cout << "n must be natural number " << endl;  return 2; }
  if (sscanf (argv[2], "%d", &m) != 1 || m < 0)
      { cout << "m must be natural number " << endl;  return 2; }
  if (sscanf (argv[3], "%lf", &eps) != 1)
      { return 2; }
  if (sscanf (argv[4], "%d", &k) != 1)
      { cout << "Can not read s\n";   return 2; }
  if ((k < 0) || (k > 4))
    {
      cout << "Wrong s" << endl;
      return 0;
    }
  if(argc == 6)
      {
        filename = argv[5];
        if(k != 0)
          {
            return -1;
          }
      }

  double* A = new double [n * n]();
  if(argc == 5)
    {
      init_a (A, n, k);
    }
  else if (argc == 6)
    {
      int file_err;
      file_err = read(A, n, filename);
      if (file_err != 0)
        {
          delete[] A;
          return 0;
        }
    }
  else
    {
      delete[] A;
      return 0;
    }
  double* val = new double [n]();
  double sum_a_ii = norm1 (A,n);
  double minor_a = norm2 (A,n);
  double NORM_A = norm (A,n);
  eps = min (eps, NORM_A*eps);
  print_matrix (A, n, m);
  bool sym = is_symmetric(A, n, eps);
  if (sym == false)
    {
      delete[] A;
      delete[] val;
      return -1;
    }
  cout << endl;
  clock_t start1 = clock();
  int its = 0;
  to_tridiagonal (A, n, eps, its);
  clock_t end1 = clock();
  double t1 = (end1 - start1) / CLOCKS_PER_SEC;

  clock_t start2 = clock();

  choleski(A,n,eps,val,its);
  clock_t end2 = clock();
  double t2 = (end2 - start2) / CLOCKS_PER_SEC;
  double minor_val = 0;
  double trace_val = 0;
  for (int i = 0; i < n; i++)
    {
      trace_val += val[i];
      minor_val += val[i]*val[i];
    }
  minor_val = sqrt(minor_val);
  double res1 = fabs(sum_a_ii - trace_val)/NORM_A;
  double res2 = fabs(minor_a - minor_val)/NORM_A;
  for (int i = 0; i < min(m,n); i++)
    {
      cout << val[i] << " ";
    }
  cout << endl;
  printf ("%s : Residual1 = %e Residual2 = %e Iterations = %d \
  Iterations1 = %d Elapsed1 = %.2f Elapsed2 = %.2f\n",
  argv[0], res1, res2, its, its / n, t1, t2);
  delete[] A;
  delete[] val;
  return 0;
}

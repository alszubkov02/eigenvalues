#include "fun.h"

bool is_symmetric (double *A, int n, double eps)
{
  for (int i = 0; i < n; i ++)
    {
      for (int j = 0; j < n; j++)
        {
          if (i == j)
            {
              continue;
            }
          if (fabs (A[i*n + j] - A[j*n + i]) > eps)
            {
              cout << "Matrix is not symmetrical " << endl;
              return false;
            }
        }
    }
  return true;
}


double f (int s, int n, int i, int j)
{
  switch(s)
    {
      case 1: return (i >= j) ? n - i : n - j;
      case 2:
        {
          if (i == j)
            return 2.0;
          if (abs(i - j) == 1)
            return -1.0;
          return 0.0;
        }
      case 3:
        {
          if (i == j && j < n - 1)
            return 1.0;
          else if (j == n - 1)
            return i + 1;
          else if (i == n - 1)
            return j + 1;
          return 0.0;
        }
      case 4: return 1.0 / (i + j + 1);
      default:
          cout << "Wrong s" << endl;
          return 6;
    }
}

void init_a (double* a, int n, int s)
{
  for(int i = 0; i < n; i++)
    {
      for(int j = 0; j < n; j++)
        {
          a[i*n + j] = f (s, n, i, j);
        }
    }
}

int read (double* a, int n, const char* name)
{
  FILE* f;
  f = fopen (name, "r");
  if(!f)
    {
      printf ("Can not read file\n");
      return -1;
    }
  for(int i = 0; i < n; i++)
    {
      for(int j = 0; j < n; j++)
        {
          if(fscanf (f, "%lf", &a[i*n+j]) != 1)
            {
              printf ("Not enough data to read");
              fclose (f);
              return -2;
          }
      }
  }
  fclose (f);
  return 0;
}

void print_matrix (double* A, int n, int m)
{
  int p = min (n,m);
  for (int i = 0; i < p; i++) // Исходная матрица
    {
      for (int j = 0; j < p ; j++)
        {
          cout << setw(10) << setprecision(3) << scientific << A[i * n + j] << " ";
        }
      cout << endl;
    }
}

double norm(double* A, int n)
{
    double max_elem = 0.0;
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            max_elem = fmax(max_elem, fabs(A[i * n + j]));
        }
    }
    return max_elem;
}

double norm1 (double *A, int n)
{
  double diag_sum = 0.0;
  for (int i = 0; i < n; ++i)
    {
      diag_sum += (A[i * n + i]);
    }
  return diag_sum;
}

double norm2 (double *A, int n)
{
  double sum = 0.0;
  for (int i = 0; i < n; ++i)
    {
      for (int j = 0; j < n; j++)
        {
          sum += A[i * n + j] * A[j * n + i];
        }
    }
  return sqrt(sum);
}

void to_tridiagonal(double* A, int n, double eps, int& its)
{
  for (int k = 0; k < n - 2; ++k)
    {
      for (int i = k + 2; i < n; ++i)
        {
          double x = A[(k + 1) * n + k];
          double y = A[i * n + k];

          if (std::fabs(y) < eps)
            {
              continue;
            }

          double r = std::sqrt(x * x + y * y);

          if (r < eps)
            {
              continue;
            }

          double c = x / r;
          double s = -y / r;

          for (int j = k; j < n; ++j)
            {
              double t1 = c * A[(k + 1) * n + j] - s * A[i * n + j];
              double t2 = s * A[(k + 1) * n + j] + c * A[i * n + j];
              A[(k + 1) * n + j] = t1;
              A[i * n + j] = t2;
            }

          for (int j = 0; j < n; ++j)
            {
              double t1 = c * A[j * n + (k + 1)] - s * A[j * n + i];
              double t2 = s * A[j * n + (k + 1)] + c * A[j * n + i];
              /*if (fabs(t1) < 1e-20 && fabs(t2) < 1e-20)
                {
                  cout << "t1 = " << t1 << " t2 = " << t2 << endl;
                }*/
              A[j * n + (k + 1)] = t1;
              A[j * n + i] = t2;
            }
        its++;
      }
  }
}

void choleski(double* A, int n, double eps,double *val, int &its)
{
  int k = n;
  while (n > 2)
    {
      val[n-1] = A_k (A,n,eps,k,its);
      n--;
    }
  if (n == 2)
    { // quadratic equation
      double c = A[0]*A[k+1] - A[1]*A[1];
      double b = -(A[0] + A[k+1]);
      double det = b*b - 4*c;
      val[0] = (-b + sqrt(det))/2.0;
      val[1] = (-b - sqrt(det))/2.0;
      A[1] = 0.;
      A[k] = 0.;
      A[0] = val[0];
      A[k+1] = val[1];
      its += 2;
    }
  else if (n == 1)
    {
      val[0] = A[0];
      its += 1;
    }
}

double A_k (double *A, int n,double eps, int k, int &its)
{
  int max_count = 20000;
  double* diag = new double[n]();
  double* lower = new double[n]();
  double s = A[k*n + (n-k-1)];
  auto add_s = [](double *A, int n, int k, double s) ->void
    {
      for (int i = 0; i < n; i++)
        {
          A[i*k + i] += s;
        }
    };
  double root = 0.;
  int count = 0;
  bool converge;
  while (fabs(A[k*n + (n-k-2)]) > eps)
    {
      its++;
      if (count > max_count)
        {
          break;
        }
      converge = true;
      count++;
      add_s(A,n,k,-s);
      for (int j = 0; j < n; j++)
        {
          if (j > 0)
            {
              if (fabs (lower[j-1]) < eps)
                {
                  root = A[j * k + j];
                }
              else
                {
                  root = A[j * k + j] - lower[j-1] * lower[j-1];
                }
            }
          else
            {
              root = A[j * k + j];
            }
          if (root >= 0)
            {
              diag[j] = sqrt(root);
            }
          else
            {
              converge = false;
              break;
            }

          if (j < n-1)
            {
              if (fabs(diag[j]) > eps)
                {
                  if (fabs (A[(j+1) * k + j]) > eps)
                    {
                      lower[j] = A[(j+1) * k + j] / diag[j];
                    }
                  else
                    {
                      lower[j] = 0.0;
                    }

                }
              else
                {
                  converge = false;
                  break;
                }
            }
        }
      if (converge == false)
        {
          if (count > max_count)
            {
              //cout <<"n = " << n << endl;
              add_s(A,n,k,s);
              break;
            }
          add_s(A,n,k,s);
          double s_tmp = s * 2;
          s -= fabs(s_tmp);
          //cout << "s = " << s << endl;
          continue;
        }
      for (int j = 0; j < n - 1; j++)// пересчёт a_ij
        {
          if (j > 0)
            {
              A[j * k + j - 1] = diag[j] * lower[j-1];
            }
          if (fabs(lower[j]) > eps)
            {
              A[j * k + j] = diag[j]*diag[j] + lower[j]*lower[j]; // диагональный
              A[j * k + j + 1] = diag[j+1] * lower[j];
            }
          else
            {
              A[j * k + j] = diag[j]*diag[j]; // диагональный
              A[j * k + j + 1] = 0.0;
            }

        }

      A[k*n + (n-k-2)] = diag[n-1] * lower[n - 2];
      A[k*n + (n-k-1)] = diag[n-1]*diag[n-1];
      add_s(A,n,k,s);
      //cout << "OK" << endl;
    }
  delete[] lower;
  delete[] diag;
  return A[k*n + (n-k-1)];
}



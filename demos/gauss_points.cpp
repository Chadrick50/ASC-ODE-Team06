// table to compare gauss points calculated with newton and autodiff/gausslegendre
#include <cmath>
#include <iomanip>
#include <iostream>

#include <implicitRK.hpp>
#include <legendre.hpp>

using namespace ASC_ode;

int main()
{
  std::cout << std::setprecision(16);
  for (int s = 1; s <= 5; s++)
  {
    auto res = GaussPointsNewton(s);
    Vector<> c(s), w(s);
    GaussLegendre(c, w);
    std::cout << "s = " << s << "\n";
    for (int j = 0; j < s; j++)
      std::cout << "  c_" << j << ": Newton " << std::setw(20) << res.nodes[j]
                << "  GaussLegendre " << std::setw(20) << c(j)
                << "  difference " << std::setw(10) << std::setprecision(2)
                << std::abs(res.nodes[j] - c(j)) << std::setprecision(16)
                << "  iterations " << res.iterations[j] << "\n";
  }
}
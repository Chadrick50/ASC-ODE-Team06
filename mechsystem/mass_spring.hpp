#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <functional>
#include "Newmark.hpp"

using namespace ASC_ode;

#include <vector.hpp>
using namespace nanoblas;


template <int D>
class Mass
{
public:
  double mass;
  Vec<D> pos;
  Vec<D> vel = 0.0;
  Vec<D> acc = 0.0;
};


template <int D>
class Fix
{
public:
  Vec<D> pos;
};


// refers to a fix or a mass, by its type and index
class Connector
{
public:
  enum CONTYPE { FIX=1, MASS=2 };
  CONTYPE type;
  size_t nr;
};

inline std::ostream & operator<< (std::ostream & ost, const Connector & con)
{
  ost << "type = " << int(con.type) << ", nr = " << con.nr;
  return ost;
}

class Spring
{
public:
  double length;  
  double stiffness;
  std::array<Connector,2> connectors;
};

// rigid connection of fixed length between two connectors
// enforced by the constraint c=... = 0 and lagrange multplier
class DistanceConstraint
{
public:
  double length;
  std::array<Connector,2> connectors;
};

template <int D>
class MassSpringSystem
{
  std::vector<Fix<D>> m_fixes;
  std::vector<Mass<D>> m_masses;
  std::vector<Spring> m_springs;
  std::vector<DistanceConstraint> m_constraints;
  Vec<D> m_gravity=0.0;
public:
  void setGravity (Vec<D> gravity) { m_gravity = gravity; }
  Vec<D> getGravity() const { return m_gravity; }

  Connector addFix (Fix<D> p)
  {
    m_fixes.push_back(p);
    return { Connector::FIX, m_fixes.size()-1 };
  }

  Connector addMass (Mass<D> m)
  {
    m_masses.push_back (m);
    return { Connector::MASS, m_masses.size()-1 };
  }
  
  size_t addSpring (Spring s) 
  {
    m_springs.push_back (s); 
    return m_springs.size()-1;
  }

  size_t addDistanceConstraint (DistanceConstraint c)
  {
    m_constraints.push_back (c);
    return m_constraints.size()-1;
  }

  auto & fixes() { return m_fixes; } 
  auto & masses() { return m_masses; } 
  auto & springs() { return m_springs; }
  auto & constraints() { return m_constraints; }

  void getState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        valmat.row(i) = m_masses[i].pos;
        dvalmat.row(i) = m_masses[i].vel;
        ddvalmat.row(i) = m_masses[i].acc;
      }
  }

  void setState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        m_masses[i].pos = valmat.row(i);
        m_masses[i].vel = dvalmat.row(i);
        m_masses[i].acc = ddvalmat.row(i);
      }
  }
};

template <int D>
std::ostream & operator<< (std::ostream & ost, MassSpringSystem<D> & mss)
{
  ost << "fixes:" << std::endl;
  for (auto f : mss.fixes())
    ost << f.pos << std::endl;

  ost << "masses: " << std::endl;
  for (auto m : mss.masses())
    ost << "m = " << m.mass << ", pos = " << m.pos << std::endl;

  ost << "springs: " << std::endl;
  for (auto sp : mss.springs())
    ost << "length = " << sp.length << ", stiffness = " << sp.stiffness
        << ", C1 = " << sp.connectors[0] << ", C2 = " << sp.connectors[1] << std::endl;
  return ost;
}


// right-hand side for the Newmark solvers: the accelerations M^{-1} F(x) of all masses
template <int D>
class MSS_Function : public NonlinearFunction
{
  MassSpringSystem<D> & mss;
public:
  MSS_Function (MassSpringSystem<D> & _mss)
    : mss(_mss) { }

  // state differs: D coordinates per mass, followed by one Lagrange multiplier per constraint
  virtual size_t dimX() const override { return D*mss.masses().size() + mss.constraints().size(); }
  virtual size_t dimF() const override { return D*mss.masses().size() + mss.constraints().size(); }

  virtual void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f = 0.0;

    size_t nm = mss.masses().size();
    size_t nc = mss.constraints().size();
    auto xmat = x.range(0, D*nm).asMatrix(nm, D);
    auto fmat = f.range(0, D*nm).asMatrix(nm, D);
    auto lambda = x.range(D*nm, D*nm+nc);   // lagrange multipliers
    auto cval   = f.range(D*nm, D*nm+nc);   // constraint equations

    // position of a fix or a mass
    auto position = [&](Connector c)
    {
      Vec<D> p;
      if (c.type == Connector::FIX)
        p = mss.fixes()[c.nr].pos;
      else
        p = xmat.row(c.nr);
      return p;
    };

    for (size_t i = 0; i < nm; i++)
      fmat.row(i) = mss.masses()[i].mass*mss.getGravity();

    for (auto spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;
        Vec<D> p1 = position(c1);
        Vec<D> p2 = position(c2);

        double force = spring.stiffness * (norm(p1-p2)-spring.length);
        Vec<D> dir12 = 1.0/norm(p1-p2) * (p2-p1);
        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += force*dir12;
        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= force*dir12;
      }

    // constriant forces lambda_k * grad c_k and constraint equations c_k
    for (size_t k = 0; k < nc; k++)
      {
        auto [c1,c2] = mss.constraints()[k].connectors;
        Vec<D> d = position(c1) - position(c2);
        double len = norm(d);
        cval(k) = len*len - mss.constraints()[k].length * mss.constraints()[k].length;
        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += 2.0*lambda(k)*d;
        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= 2.0*lambda(k)*d;
      }

    for (size_t i = 0; i < nm; i++)
      fmat.row(i) *= 1.0/mss.masses()[i].mass;
  }
  
  virtual void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    // numerical differentiation, the exact derivative is an exercise
    double eps = 1e-8;
    Vector<> xl(dimX()), xr(dimX()), fl(dimF()), fr(dimF());
    for (size_t i = 0; i < dimX(); i++)
      {
        xl = x;
        xl(i) -= eps;
        xr = x;
        xr(i) += eps;
        evaluate (xl, fl);
        evaluate (xr, fr);
        df.col(i) = 1/(2*eps) * (fr-fl);
      }
  }
  
};

// simulate the system with the generalized alpha method:
// state is extended by the Lagrange multipliers (IC 0)
// mass function is a projector onto the coordinates of the masses, so the multiplier rows read 0 = c
// then callback receives the full state (coordinates and multipliers).
template <int D>
void SimulateMSS (MassSpringSystem<D> & mss, double tend, int steps, double rhoinf = 0.8,
                  std::function<void(double,VectorView<double>)> callback = nullptr)
{
  auto rhs = std::make_shared<MSS_Function<D>>(mss);
  size_t dim = rhs->dimX();
  size_t ndofs = D*mss.masses().size();
  auto mass = std::make_shared<Projector>(dim, 0, ndofs);

  Vector<> x(dim), dx(dim), ddx(dim);
  x = 0.0; dx = 0.0; ddx = 0.0;
  mss.getState (x.range(0, ndofs), dx.range(0, ndofs), ddx.range(0, ndofs));
  rhs->evaluate (x, ddx);            // initial acceleration (multipliers 0)
  ddx.range(ndofs, dim) = 0.0;

  SolveODE_Alpha (tend, steps, rhoinf, x, dx, ddx, rhs, mass, callback);

  mss.setState (x.range(0, ndofs), dx.range(0, ndofs), ddx.range(0, ndofs));
}
#endif

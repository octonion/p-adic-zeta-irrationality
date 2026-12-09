Correlated Hasse-contact pole-grade bound
=======================================

These files accompany the theorem proved in the response. They verify exact
arithmetic formulas and finite toy algebra, NOT the outstanding modular
formal-integral compatibility (F), analytic comparison (N), or any claimed
irrationality/transcendence conclusion.

Run with Python 3:
  python correlated_pole_grade_budget.py
  python test_correlated_pole_grade.py

The first program uses only the standard library and the included
zeta_profile_budget_certificate.py. The second additionally uses SymPy.

The local correlation is this: if a weight-s covector is represented by
P(f,X)=(b(f)X-a(f))^j Q(f,X), and b(f(q))x(q)-a(f(q)) belongs to ell Z_ell[[q]],
then its k-th divided X derivative is divisible by ell^max(j-k,0).
The k-th BGG component multiplies a raw row of depth s-k, so all components
have common maximum depth s-j through N<ell^2. These give a nested, saturated
source flag with ranks (s-j) max(D-C-j deg(a,b)+1,0).

Numerical conventions:
  m=1+sum(weights), c=(p+1)/12, kappa_a=sum(s>=a)s.
  chi_a(x)=(a-1)*sum_{s>=a}max(1-(s-a+1)*c*x,0).
  L_contact(xi)=integral_xi^m sum_a min(m-x,kappa_a-chi_a(x)) dx.
  J_j(xi)=integral_0^xi max(1-j*c*x,0) dx.
  S_contact(xi)=xi*sum_s s^2-sum_s sum_{j=1}^{s-1}(s-j)*J_j(xi).
  tau_full=2*(S_contact+L_contact)/m^2.

The program also reports the version retaining the old single-contact
small-prime source cost. Each integral is piecewise quadratic, and every
stationary point and breakpoint is checked with rational arithmetic.
Optimization includes xi=1 as a closed endpoint: when the output reports
xi_exact=1, this is an infimum approached with xi>1, not an admissible
attained optimizer.

The two exact checks at admissible cutoffs are:
  p=2, weights={3}, xi=6/5:
    large-prime D^2 saving >=37/75;
    full-contact arithmetic type <=1439/600.
  p=2, weights={3,5}, xi=2:
    large-prime D^2 saving >=2;
    full-contact arithmetic type <=1018/243.

The toy tests do not use the genuine modular scalar source. They test the
Hasse-contact divisibility and compute actual rational scalar pivot
valuations by integral column elimination at the selected auxiliary prime.

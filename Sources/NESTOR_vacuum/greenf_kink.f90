!*******************************************************************************
!>  @file greenf_kink.f90
!>  @brief Contains module @ref greenf_kink.
!
!  Note separating the Doxygen comment block here so detailed description is
!  found in the Module not the file.
!
!>  Defines the values that the analytic approximations of greenf take on the
!>  nodes about their kinks.
!>
!>  In S = 2*TAN(s/2) and T = 2*TAN(t/2), s and t the steps of u and v from the
!>  source point, the approximations are g = Q**(-1/2) and k = P*Q**(-3/2),
!>  Q = a*S**2 + b*S*T + c*T**2 the quadratic form of ga1 and P that of ga2.
!>  They vanish with a kink on the lines s = pi and t = pi, where the Green's
!>  function is smooth, so the trapezoidal sums of greenf are in error there.
!>
!>  On each line of the grid across a kink, values on the node of the kink and
!>  its two neighbours on the line, or on the two nodes on either side of the
!>  kink where it lies midway between nodes, make up the errors of the sums of
!>  g and k along the line for the weights 1, COS and SIN of the angle. Where
!>  the grid step resolves the width of the kink on the line, the errors are
!>  those of the expansion of the approximations about the kink. Where it does
!>  not, about the point where the kinks cross, the sums of the line are set
!>  against the integrals, which are elementary. Near the source the sums also
!>  hold the error of the peak of the approximations, which that of the
!>  Green's function cancels, and they are not used.
!>
!>  With every line exact the sum over the grid still misses the integral
!>  about the point where the kinks cross. In the steps x and y of u and v
!>  from that point g tends to |x*y|/(4*SQRT(a*y**2 + b*x*y + c*x**2)). By
!>  Poisson summation the value missing at the crossing node is the sum of the
!>  transform of that function over the dual lattice off its axes, the axes
!>  being the lines of the grid, and the transform is a mixed second
!>  derivative in the indices of the lattice. k follows by differentiating in
!>  a, b and c.
!>
!>  @ref greenf_kink::kink_setup, @ref greenf_kink::kink_grid,
!>  @ref greenf_kink::kink_image and @ref greenf_kink::kink_image_sums place
!>  the values on the grid of greenf for one source point.
!*******************************************************************************
      MODULE greenf_kink
      USE stel_kinds, ONLY: dp
      USE stel_constants, ONLY: pi

      IMPLICIT NONE

      PRIVATE
      PUBLIC :: kink_context

!>  Index of the lines of v in the quantities of @ref kink_context.
      INTEGER, PARAMETER  :: v = 1
!>  Index of the lines of u in the quantities of @ref kink_context.
      INTEGER, PARAMETER  :: u = 2
!>  Product h*p of the grid step and the modulus p of @ref kink_weights up to
!>  which a line takes the values of the expansion of its kink.
      REAL(dp), PARAMETER :: width_series = 0.5_dp
!>  Product h*p from which the line takes the values of its own sums.
      REAL(dp), PARAMETER :: width_sums = 1.0_dp
!>  Resolution of the peak at the source on a line, as the logarithm of the
!>  error of the kink over the error of the peak in the sums of the line, up
!>  to which the sums are not used.
      REAL(dp), PARAMETER :: peak_source = 10.0_dp
!>  Resolution from which the sums of the line are used in full.
      REAL(dp), PARAMETER :: peak_sums = 14.0_dp
!>  Further resolution required of a line before its values take the ratio of
!>  its own sums for the weights 1 and EXP(-i*t) in place of that of the
!>  expansion. In that ratio the error of the peak counts twice the square of
!>  the harmonic the values are used for.
      REAL(dp), PARAMETER :: peak_spread = 6.0_dp
!>  Number of points of the dual lattice summed in each index at the crossing
!>  of the kinks; the rest is integrated by the midpoint rule.
      INTEGER, PARAMETER  :: ndual = 8

!-------------------------------------------------------------------------------
!>  Quantities of the values about the kinks for one source point. Those with
!>  a last index of two hold the lines of v at index @ref v and the lines of u
!>  at index @ref u.
!-------------------------------------------------------------------------------
      TYPE :: kink_context
!>  Index in u of the source point, from zero.
         INTEGER                                    :: ku0
!>  Index in v of the source point, from zero.
         INTEGER                                    :: kv0
!>  Offset in tanu of the steps of u from the source point.
         INTEGER                                    :: iuoff
!>  Offset in tanv of the steps of v from the source point.
         INTEGER                                    :: ivoff
!>  Offset of the nodes on the kink of u.
         INTEGER                                    :: kua
!>  Index in u, before it wraps, of the first node about the kink of a line
!>  of u.
         INTEGER                                    :: kfu
!>  Index in v, before it wraps, of the first node about the kink of a line
!>  of v.
         INTEGER                                    :: kfv
!>  True where the kink of a line lies midway between two nodes.
         LOGICAL, DIMENSION(2)                      :: mid
!>  Step of the angle along a line. For nv = 1 that of v is the spacing of
!>  the images.
         REAL(dp), DIMENSION(2)                     :: h
!>  Coefficients of the quadratic form of ga1 in the order of @ref kink_line.
         REAL(dp), DIMENSION(3,2)                   :: g
!>  Coefficients of the quadratic form of ga2 in the same order.
         REAL(dp), DIMENSION(3,2)                   :: p
!>  Constants of the lines, from @ref kink_steps.
         REAL(dp), DIMENSION(7,2)                   :: st
!>  EXP(-i*t) at the steps t of the angle along a line from the source.
         COMPLEX(dp), DIMENSION(:,:), ALLOCATABLE   :: w
!>  For nv = 1, sums of ga1 and ga1*ga2 over the images by node of u.
         REAL(dp), DIMENSION(:,:), ALLOCATABLE      :: rows
!>  For nv = 1, weights of those sums, from @ref kink_weights.
         REAL(dp), DIMENSION(:,:), ALLOCATABLE      :: wrow
!>  Tangent of the line whose integrals are kept, by its step from the
!>  source. Zero where none are kept.
         REAL(dp), DIMENSION(:,:), ALLOCATABLE      :: skept
!>  Integrals kept for the weight 1.
         REAL(dp), DIMENSION(:,:,:), ALLOCATABLE    :: m0
!>  Integrals kept for the weight EXP(-i*t).
         COMPLEX(dp), DIMENSION(:,:,:), ALLOCATABLE :: m1
      CONTAINS
         FINAL     :: kink_destructor
         PROCEDURE :: setup => kink_setup
         PROCEDURE :: grid => kink_grid
         PROCEDURE :: image => kink_image
         PROCEDURE :: image_sums => kink_image_sums
         PROCEDURE :: keep => kink_keep
         PROCEDURE :: pair => kink_pair
         PROCEDURE :: weights => kink_weights
         PROCEDURE :: corner => kink_corner
         PROCEDURE :: steps => kink_steps
         PROCEDURE :: line_values => kink_line_values
         PROCEDURE :: moments => kink_moments
         PROCEDURE :: phase_table => kink_phase_table
         PROCEDURE :: line => kink_line
         PROCEDURE :: spread => kink_spread
         PROCEDURE :: expansion => kink_expansion
      END TYPE

      CONTAINS

!-------------------------------------------------------------------------------
!>  @brief Smooth step from zero to one.
!>
!>  @param[in] x Argument.
!>  @returns Zero for x below zero, one for x above one and x**2*(3 - 2*x)
!>           between.
!-------------------------------------------------------------------------------
      PURE FUNCTION smooth_step(x)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp)             :: smooth_step
      REAL(dp), INTENT(IN) :: x

!  Local Variables
      REAL(dp)             :: t

!  Start of executable code
      t = MIN(1.0_dp, MAX(0.0_dp, x))
      smooth_step = t*t*(3 - 2*t)

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Factors of the integrals of the approximations along a line.
!>
!>  With t0 = 2*i, z = 4*c*Q(t0)/Q'(t0)**2 and G(z) = ATANH(SQRT(z))/SQRT(z),
!>  the integral of dT/((T - t0)*SQRT(Q)) over the real line is
!>  J = -4*SQRT(c)*G/Q'(t0), and dJ/dt0 = 2*SQRT(c)*(G - 1)/Q(t0). Where z is
!>  small the differences that vanish with Q(t0) are summed as series.
!>
!>  @param[in] q0    Q at t0.
!>  @param[in] q1    Derivative of Q at t0.
!>  @param[in] c     Coefficient of T**2 in Q.
!>  @param[in] delta Discriminant of Q over four, with its sign reversed.
!>  @returns J, dJ/dt0, (J - SQRT(c)*Q'/delta)/Q and
!>           (dJ/dt0 - 2*c*SQRT(c)/delta - Q'*(J - SQRT(c)*Q'/delta)/Q)/Q at
!>           t0.
!-------------------------------------------------------------------------------
      PURE FUNCTION moment_factors(q0, q1, c, delta)

      IMPLICIT NONE

!  Declare Arguments
      COMPLEX(dp), DIMENSION(4) :: moment_factors
      COMPLEX(dp), INTENT(IN)   :: q0
      COMPLEX(dp), INTENT(IN)   :: q1
      REAL(dp), INTENT(IN)      :: c
      REAL(dp), INTENT(IN)      :: delta

!  Local Variables
      COMPLEX(dp)               :: iq0
      COMPLEX(dp)               :: iq1
      COMPLEX(dp)               :: z
      COMPLEX(dp)               :: w
      COMPLEX(dp)               :: gm
      COMPLEX(dp)               :: cjp
      COMPLEX(dp)               :: rq
      COMPLEX(dp)               :: bq
      COMPLEX(dp)               :: ser
      COMPLEX(dp)               :: sr
      COMPLEX(dp)               :: sb
      REAL(dp)                  :: rc
      REAL(dp)                  :: idel
      INTEGER                   :: j

!  Start of executable code
      rc = SQRT(c)
      idel = 1/delta
      iq1 = CONJG(q1)/(REAL(q1, dp)*REAL(q1, dp) + AIMAG(q1)*AIMAG(q1))
      z = 4*c*q0*iq1*iq1

!  gm is G - 1, cjp the second factor, rq the third and bq the fourth
      IF (REAL(z, dp)*REAL(z, dp) + AIMAG(z)*AIMAG(z) .LT. 1.0E-4_dp) THEN
         ser = 0.0_dp
         sr = 0.0_dp
         sb = 0.0_dp
         DO j = 6, 0, -1
            ser = ser*z + 1/(2*j + 3.0_dp)
            sr = sr*z + (2*j + 2)/(2*j + 3.0_dp)
            sb = sb*z + (2*j + 2)/(2*j + 5.0_dp)
         END DO
         gm = z*ser
         cjp = 8*c*rc*iq1*iq1*ser
         rq = 16*c*rc*iq1*iq1*iq1*sr
         bq = -32*c*c*rc*iq1*iq1*iq1*iq1*sb
      ELSE
         iq0 = CONJG(q0)/(REAL(q0, dp)*REAL(q0, dp) + AIMAG(q0)*AIMAG(q0))
         w = SQRT(z)
         gm = 1 - w
         gm = (1 + w)*CONJG(gm)/(REAL(gm, dp)*REAL(gm, dp) +                   &
                                 AIMAG(gm)*AIMAG(gm))
         gm = LOG(gm)*CONJG(w)/(2*(REAL(w, dp)*REAL(w, dp) +                   &
                                   AIMAG(w)*AIMAG(w))) - 1
         cjp = 2*rc*gm*iq0
         rq = (-4*rc*(gm + 1)*iq1 - rc*idel*q1)*iq0
         bq = (cjp - 2*c*rc*idel - q1*rq)*iq0
      END IF

      moment_factors(1) = -4*rc*(gm + 1)*iq1
      moment_factors(2) = cjp
      moment_factors(3) = rq
      moment_factors(4) = bq

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Integrals of the approximations along a line of the grid, kept in
!>  the context.
!>
!>  On the line of the tangent s of the other angle, Q = c*T**2 + b*s*T
!>  + a*s**2 and P = cc*T**2 + bb*s*T + aa*s**2. With the factors of
!>  @ref moment_factors at t0 = 2*i, the integral of g over a period of t is
!>  2*AIMAG(J) and that of g*EXP(-i*t) is -4*dJ/dt0. For k,
!>  P/((T - t0)*Q**(3/2)) is reduced to 1/((T - t0)*SQRT(Q)) and a derivative.
!>  The integrals of g and of k over a period of t are kept in m0 and those of
!>  g*EXP(-i*t) and k*EXP(-i*t) in m1.
!>
!>  @param[in,out] this A @ref kink_context object.
!>  @param[in]     s    Tangent of the other angle on the line.
!>  @param[in]     uv   @ref v for a line of v and @ref u for a line of u.
!>  @param[in]     d    Number of steps of the line from the source.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_moments(this, s, uv, d)

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(INOUT) :: this
      REAL(dp), INTENT(IN)                :: s
      INTEGER, INTENT(IN)                 :: uv
      INTEGER, INTENT(IN)                 :: d

!  Local Variables
      COMPLEX(dp), DIMENSION(4)           :: f
      COMPLEX(dp)                         :: q0
      COMPLEX(dp)                         :: q1
      COMPLEX(dp)                         :: p0
      COMPLEX(dp)                         :: p1
      COMPLEX(dp)                         :: alpha
      REAL(dp)                            :: rc
      REAL(dp)                            :: delta

!  Start of executable code
!  Q, P and their derivatives at t0 = 2*i
      q0 = CMPLX(this%g(1,uv)*s*s - 4*this%g(3,uv), 2*this%g(2,uv)*s, dp)
      q1 = CMPLX(this%g(2,uv)*s, 4*this%g(3,uv), dp)
      p0 = CMPLX(this%p(1,uv)*s*s - 4*this%p(3,uv), 2*this%p(2,uv)*s, dp)
      p1 = CMPLX(this%p(2,uv)*s, 4*this%p(3,uv), dp)
      rc = SQRT(this%g(3,uv))
      delta = s*s*(4*this%g(1,uv)*this%g(3,uv) -                               &
                   this%g(2,uv)*this%g(2,uv))/4

      f = moment_factors(q0, q1, this%g(3,uv), delta)
      alpha = (this%g(3,uv)*CMPLX(this%p(2,uv)*s, 2*this%p(3,uv), dp) -        &
               this%g(2,uv)*s*this%p(3,uv)/2)/delta
      this%m0(1,d,uv) = 2*AIMAG(f(1))
      this%m1(1,d,uv) = -4*f(2)
      this%m0(2,d,uv) = 2*AIMAG(p0*f(3) + 2*alpha/rc)
      this%m1(2,d,uv) = -4*(p1*f(3) + p0*f(4) +                                &
                            2*this%g(3,uv)*this%p(3,uv)/(delta*rc))

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Weights of the sums of a line against the expansion of its kink.
!>
!>  Along the line the approximations are singular where Q vanishes, at
!>  T = s*(-b +- i*SQRT(4*a*c - b**2))/(2*c), of modulus p. The approximations
!>  leave the straight slopes of the kink at a distance 4/p from it, so the
!>  expansion of the kink in the grid step h holds while h*p is small, and the
!>  sums of the line are used where it is not. For p < 2 the singular point
!>  lies over the source at a height eta in t, and the sums hold the error of
!>  the peak there as well, which falls as EXP(-n*eta) with the number n of
!>  nodes while that of the kink falls as h**2.
!>
!>  @param[in] this A @ref kink_context object.
!>  @param[in] s    Tangent of the other angle on the line.
!>  @param[in] n    Number of nodes on the line.
!>  @param[in] uv   @ref v for a line of v and @ref u for a line of u.
!>  @returns The weights of the sums of the line for the weights 1 and
!>           EXP(-i*t): 1 where the line takes the values of its own sums, 0
!>           where it takes those of the expansion.
!-------------------------------------------------------------------------------
      PURE FUNCTION kink_weights(this, s, n, uv)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp), DIMENSION(2)           :: kink_weights
      CLASS (kink_context), INTENT(IN) :: this
      REAL(dp), INTENT(IN)             :: s
      INTEGER, INTENT(IN)              :: n
      INTEGER, INTENT(IN)              :: uv

!  Local Variables
      REAL(dp)                         :: x
      REAL(dp)                         :: y
      REAL(dp)                         :: res
      REAL(dp)                         :: wk

!  Start of executable code
      x = -this%g(2,uv)*s/(2*this%g(3,uv))
      y = ABS(s)*SQRT(4*this%g(1,uv)*this%g(3,uv) -                            &
                      this%g(2,uv)*this%g(2,uv))/(2*this%g(3,uv))
      wk = smooth_step((this%h(uv)*SQRT(x*x + y*y) - width_series)/            &
                       (width_sums - width_series))
      kink_weights = wk
      IF (wk .GT. 0 .AND. x*x + y*y .LT. 4) THEN
         res = n*LOG(((2 + y)*(2 + y) + x*x)/((2 - y)*(2 - y) + x*x))/2        &
             + 2*LOG(this%h(uv))
         kink_weights(1) = wk*smooth_step((res - peak_source)/                 &
                                          (peak_sums - peak_source))
         kink_weights(2) = wk*smooth_step((res - peak_source - peak_spread)/   &
                                          (peak_sums - peak_source))
      END IF

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Constants of the lines of one direction for a source point.
!>
!>  Across a kink on a node the trapezoidal sum of |x|, |x|**3 and |x|**5 less
!>  the integral is -h**2/6, h**4/60 and -h**6/126; across a kink midway
!>  between two nodes it is h**2/12, -7*h**4/480 and 31*h**6/4032. The step h
!>  and whether the kink lies midway are those the context holds for the
!>  direction.
!>
!>  In 1 to 3 the constants are COS(h/2), 1/(2*h*(COS(3*h/2) - COS(h/2))) and
!>  1/(2*h*SIN(h/2)) where the kink lies between nodes, and 1,
!>  1/(2*h*(1 - COS(h))) and 1/(2*h*SIN(h)) where it lies on a node, the last
!>  two zero for the weight 1 alone. In 4 to 6 they are the sums less the
!>  integrals of |x|, |x|**3 and |x|**5 over 4*SQRT(c), and in 7 the ratio of
!>  the sums less the integrals of |x|*EXP(-i*t) and |x|.
!>
!>  @param[in,out] this A @ref kink_context object.
!>  @param[in]     n    Number of nodes on a line. A line of fewer than five
!>                      nodes takes the values for the weight 1 alone.
!>  @param[in]     c    Coefficient of T**2 in Q on the lines.
!>  @param[in]     uv   @ref v for the lines of v and @ref u for the lines of
!>                      u.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_steps(this, n, c, uv)

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(INOUT) :: this
      INTEGER, INTENT(IN)                 :: n
      REAL(dp), INTENT(IN)                :: c
      INTEGER, INTENT(IN)                 :: uv

!  Local Variables
      REAL(dp)                            :: h2
      REAL(dp)                            :: h4
      REAL(dp)                            :: h6

!  Start of executable code
      h2 = this%h(uv)*this%h(uv)
      h4 = h2*h2
      h6 = h4*h2
      this%st(1:3,uv) = (/ 1.0_dp, 0.0_dp, 0.0_dp /)
      IF (this%mid(uv)) THEN
         this%st(1,uv) = COS(this%h(uv)/2)
         IF (n .GE. 5) THEN
            this%st(2,uv) = 1/(2*this%h(uv)*(COS(3*this%h(uv)/2) -             &
                                             COS(this%h(uv)/2)))
            this%st(3,uv) = 1/(2*this%h(uv)*SIN(this%h(uv)/2))
         END IF
         this%st(4:6,uv) = (/ h2/12, -7*h4/480, 31*h6/4032 /)
      ELSE
         IF (n .GE. 5) THEN
            this%st(2,uv) = 1/(2*this%h(uv)*(1 - COS(this%h(uv))))
            this%st(3,uv) = 1/(2*this%h(uv)*SIN(this%h(uv)))
         END IF
         this%st(4:6,uv) = (/ -h2/6, h4/60, -h6/126 /)
      END IF
      this%st(7,uv) = this%st(5,uv)/(2*this%st(4,uv)) - 1
      this%st(4:6,uv) = this%st(4:6,uv)/(4*SQRT(c))

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Values on the nodes about a kink that make up the errors of a line.
!>
!>  The values add h*SUM(v*EXP(-i*n*t)) to the sum of the line for the weight
!>  EXP(-i*n*t), and cancel its error for n = 0 and n = 1, hence for n = -1.
!>
!>  @param[in] this A @ref kink_context object.
!>  @param[in] e0   Sum less integral for the weight 1.
!>  @param[in] e1   Sum less integral for the weight EXP(-i*t).
!>  @param[in] uv   @ref v for a line of v and @ref u for a line of u.
!>  @returns The values for the nodes at -h, 0 and h from the kink, or at
!>           -3*h/2, -h/2, h/2 and 3*h/2 where it lies between nodes.
!-------------------------------------------------------------------------------
      PURE FUNCTION kink_spread(this, e0, e1, uv)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp), DIMENSION(4)           :: kink_spread
      CLASS (kink_context), INTENT(IN) :: this
      REAL(dp), INTENT(IN)             :: e0
      COMPLEX(dp), INTENT(IN)          :: e1
      INTEGER, INTENT(IN)              :: uv

!  Local Variables
      REAL(dp)                         :: even
      REAL(dp)                         :: odd
      REAL(dp)                         :: inner

!  Start of executable code
      odd = -AIMAG(e1)*this%st(3,uv)
      IF (this%mid(uv)) THEN
         even = (REAL(e1, dp) + e0*this%st(1,uv))*this%st(2,uv)
         inner = -e0/(2*this%h(uv)) - even
         kink_spread = (/ even, inner - odd, inner + odd, even /)
      ELSE
         even = -(e0 + REAL(e1, dp))*this%st(2,uv)
         kink_spread = (/ even - odd, -e0/this%h(uv) - 2*even, even + odd,     &
                          0.0_dp /)
      END IF

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Expansion of the approximations about the kink of a line.
!>
!>  In w = 1/T the approximations are |w|/SQRT(c) times a power series: that
!>  of (1 + be*w + ga*w**2)**(-1/2) for g and that of
!>  (cc/c + bp*w + ap*w**2)*(1 + be*w + ga*w**2)**(-3/2) for k, with
!>  be = b*s/c, ga = a*s**2/c, bp = bb*s/c and ap = aa*s**2/c. In the distance
!>  x along the line from the kink w = -TAN(x/2)/2, which turns them into
!>  |x|/(4*SQRT(c)) times a series in x.
!>
!>  @param[in] this A @ref kink_context object.
!>  @param[in] s    Tangent of the other angle on the line.
!>  @param[in] uv   @ref v for a line of v and @ref u for a line of u.
!>  @returns The coefficients of x**0 to x**4 of the series of g and of k.
!-------------------------------------------------------------------------------
      PURE FUNCTION kink_expansion(this, s, uv)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp), DIMENSION(2,0:4)       :: kink_expansion
      CLASS (kink_context), INTENT(IN) :: this
      REAL(dp), INTENT(IN)             :: s
      INTEGER, INTENT(IN)              :: uv

!  Local Variables
      REAL(dp), DIMENSION(2,0:4)       :: sw
      REAL(dp), DIMENSION(4)           :: d
      REAL(dp)                         :: be
      REAL(dp)                         :: ga
      REAL(dp)                         :: bp
      REAL(dp)                         :: ap

!  Start of executable code
!  Series in w of g and k over |w|/SQRT(c); d is that of the power -3/2
      be = this%g(2,uv)*s/this%g(3,uv)
      ga = this%g(1,uv)*s*s/this%g(3,uv)
      bp = this%p(2,uv)*s/this%g(3,uv)
      ap = this%p(1,uv)*s*s/this%g(3,uv)
      sw(1,0) = 1.0_dp
      sw(1,1) = -be/2
      sw(1,2) = -ga/2 + 3*be*be/8
      sw(1,3) = be*(3*ga/4 - 5*be*be/16)
      sw(1,4) = 3*ga*ga/8 + be*be*(35*be*be/128 - 15*ga/16)
      d(1) = -3*be/2
      d(2) = -3*ga/2 + 15*be*be/8
      d(3) = be*(15*ga/4 - 35*be*be/16)
      d(4) = 15*ga*ga/8 + be*be*(315*be*be/128 - 105*ga/16)
      sw(2,0) = this%p(3,uv)/this%g(3,uv)
      sw(2,1) = bp + sw(2,0)*d(1)
      sw(2,2) = ap + bp*d(1) + sw(2,0)*d(2)
      sw(2,3) = ap*d(1) + bp*d(2) + sw(2,0)*d(3)
      sw(2,4) = ap*d(2) + bp*d(3) + sw(2,0)*d(4)

!  Series in x of g and k over |x|/(4*SQRT(c))
      kink_expansion(:,0) = sw(:,0)
      kink_expansion(:,1) = -sw(:,1)/4
      kink_expansion(:,2) = sw(:,0)/12 + sw(:,2)/16
      kink_expansion(:,3) = -sw(:,1)/24 - sw(:,3)/64
      kink_expansion(:,4) = sw(:,0)/120 + sw(:,2)/64 + sw(:,4)/256

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Values of the approximations on the nodes about the kink of a line.
!>
!>  For a line of v, s is the tangent of the step of u and the coefficients of
!>  ga1 and ga2 are in the order (uu, uv, vv). For a line of u, s is the
!>  tangent of the step of v and the order is (vv, uv, uu).
!>
!>  The sum less the integral of the expansion of @ref kink_expansion follows
!>  term by term from those of |x|, |x|**3 and |x|**5 for the weight 1, and
!>  likewise for EXP(-i*t) = -COS(x) + i*SIN(x). The sums of the line less its
!>  integrals take their place by the weights of @ref kink_weights.
!>
!>  @param[in] this A @ref kink_context object.
!>  @param[in] s    Tangent of the other angle on the line.
!>  @param[in] w    Weights of the sums of the line, from @ref kink_weights.
!>  @param[in] x0   Sums of ga1 and of ga1*ga2 over the nodes of the line,
!>                  times h, less the integrals. Read where w is not zero.
!>  @param[in] x1   The same for the sums and integrals times EXP(-i*t).
!>  @param[in] uv   @ref v for a line of v and @ref u for a line of u.
!>  @returns The values of ga1 and of ga1*ga2 for the nodes about the kink, in
!>           the order of the angle.
!-------------------------------------------------------------------------------
      PURE FUNCTION kink_line(this, s, w, x0, x1, uv)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp), DIMENSION(4,2)              :: kink_line
      CLASS (kink_context), INTENT(IN)      :: this
      REAL(dp), INTENT(IN)                  :: s
      REAL(dp), DIMENSION(2), INTENT(IN)    :: w
      REAL(dp), DIMENSION(2), INTENT(IN)    :: x0
      COMPLEX(dp), DIMENSION(2), INTENT(IN) :: x1
      INTEGER, INTENT(IN)                   :: uv

!  Local Variables
      REAL(dp), DIMENSION(2,0:4)            :: sx
      REAL(dp), DIMENSION(2)                :: e0
      COMPLEX(dp), DIMENSION(2)             :: e1
      INTEGER                               :: k

!  Start of executable code
!  Sums less integrals of the expansion for the weights 1 and
!  -COS(x) + i*SIN(x)
      sx = this%expansion(s, uv)
      e0 = this%st(4,uv)*sx(:,0) + this%st(5,uv)*sx(:,2)                       &
         + this%st(6,uv)*sx(:,4)
      e1 = CMPLX(-this%st(4,uv)*sx(:,0)                                        &
                 - this%st(5,uv)*(sx(:,2) - sx(:,0)/2)                         &
                 - this%st(6,uv)*(sx(:,4) - sx(:,2)/2 + sx(:,0)/24),           &
                 this%st(5,uv)*sx(:,1)                                         &
                 + this%st(6,uv)*(sx(:,3) - sx(:,1)/6), dp)

      IF (w(1) .GT. 0) THEN
         e1 = w(2)*x1 + (1 - w(2))*(e1 + this%st(7,uv)*w(1)*(x0 - e0))
         e0 = w(1)*x0 + (1 - w(1))*e0
      END IF

      DO k = 1, 2
         kink_line(:,k) = this%spread(e0(k), e1(k), uv)
      END DO

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Summands of the values at the crossing of the kinks.
!>
!>  U is Q**(-1/2) for g and P*Q**(-3/2) for k, with
!>  Q = q(1)*n**2 - q(2)*n*m + q(3)*m**2 and P likewise from p.
!>
!>  @param[in] q  Coefficients of Q.
!>  @param[in] p  Coefficients of P.
!>  @param[in] xn Index n of the dual lattice.
!>  @returns U, dU/dn, dU/dm and d2U/(dn dm) of g and of k at m = 1, ...,
!>           ndual and at m = ndual + 1/2.
!-------------------------------------------------------------------------------
      PURE FUNCTION dual_summands(q, p, xn)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp), DIMENSION(ndual + 1,4,2) :: dual_summands
      REAL(dp), DIMENSION(3), INTENT(IN) :: q
      REAL(dp), DIMENSION(3), INTENT(IN) :: p
      REAL(dp), INTENT(IN)               :: xn

!  Local Variables
      REAL(dp), DIMENSION(ndual + 1)     :: xm
      REAL(dp), DIMENSION(ndual + 1)     :: qv
      REAL(dp), DIMENSION(ndual + 1)     :: qn
      REAL(dp), DIMENSION(ndual + 1)     :: qm
      REAL(dp), DIMENSION(ndual + 1)     :: pv
      REAL(dp), DIMENSION(ndual + 1)     :: pn
      REAL(dp), DIMENSION(ndual + 1)     :: pm
      REAL(dp), DIMENSION(ndual + 1)     :: r
      REAL(dp), DIMENSION(ndual + 1)     :: r2
      REAL(dp), DIMENSION(ndual + 1)     :: r3
      REAL(dp), DIMENSION(ndual + 1)     :: r5
      INTEGER                            :: m

!  Start of executable code
      DO m = 1, ndual
         xm(m) = m
      END DO
      xm(ndual + 1) = ndual + 0.5_dp

      qv = q(1)*xn*xn - q(2)*xn*xm + q(3)*xm*xm
      qn = 2*q(1)*xn - q(2)*xm
      qm = 2*q(3)*xm - q(2)*xn
      pv = p(1)*xn*xn - p(2)*xn*xm + p(3)*xm*xm
      pn = 2*p(1)*xn - p(2)*xm
      pm = 2*p(3)*xm - p(2)*xn
      r = 1/SQRT(qv)
      r2 = r*r
      r3 = r*r2
      r5 = r3*r2

      dual_summands(:,1,1) = r
      dual_summands(:,2,1) = -qn*r3/2
      dual_summands(:,3,1) = -qm*r3/2
      dual_summands(:,4,1) = 3*qn*qm*r5/4 + q(2)*r3/2
      dual_summands(:,1,2) = pv*r3
      dual_summands(:,2,2) = pn*r3 - 3*pv*qn*r5/2
      dual_summands(:,3,2) = pm*r3 - 3*pv*qm*r5/2
      dual_summands(:,4,2) = -p(2)*r3 - 3*(pm*qn + pn*qm - pv*q(2))*r5/2       &
                           + 15*pv*qn*qm*r5*r2/4

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Sum over a quadrant of the dual lattice at the crossing of the kinks.
!>
!>  The mixed derivative of U is summed over n, m = 1, ..., ndual and the rest
!>  is integrated by the midpoint rule, which gives derivatives of U at
!>  ndual + 1/2. Where the kink of v lies midway between two nodes the terms
!>  alternate in m and the rest in m is half the next term.
!>
!>  @param[in] q   Coefficients of Q in @ref dual_summands.
!>  @param[in] p   Coefficients of P in @ref dual_summands.
!>  @param[in] mid True where the kink of v lies midway between two nodes.
!>  @returns The sums of g and of k.
!-------------------------------------------------------------------------------
      PURE FUNCTION dual_sums(q, p, mid)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp), DIMENSION(2)             :: dual_sums
      REAL(dp), DIMENSION(3), INTENT(IN) :: q
      REAL(dp), DIMENSION(3), INTENT(IN) :: p
      LOGICAL, INTENT(IN)                :: mid

!  Local Variables
      REAL(dp), DIMENSION(ndual + 1,4,2) :: u
      REAL(dp), DIMENSION(ndual)         :: wm
      INTEGER                            :: n
      INTEGER                            :: m
      INTEGER                            :: k

!  Local Parameters
!  Factor of the next term in the rest of an alternating sum.
      REAL(dp), PARAMETER                :: half = 0.5_dp - MOD(ndual + 1, 2)

!  Start of executable code
      wm = 1.0_dp
      IF (mid) THEN
         wm(1:ndual:2) = -1.0_dp
      END IF
      m = ndual + 1

      dual_sums = 0.0_dp
      DO n = 1, ndual
         u = dual_summands(q, p, REAL(n, dp))
         DO k = 1, 2
            dual_sums(k) = dual_sums(k) + SUM(wm*u(1:ndual,4,k))
            IF (mid) THEN
               dual_sums(k) = dual_sums(k) + half*u(m,4,k)
            ELSE
               dual_sums(k) = dual_sums(k) - u(m,2,k)
            END IF
         END DO
      END DO

!  Rest of the sum in n
      u = dual_summands(q, p, ndual + 0.5_dp)
      DO k = 1, 2
         dual_sums(k) = dual_sums(k) - SUM(wm*u(1:ndual,3,k))
         IF (mid) THEN
            dual_sums(k) = dual_sums(k) - half*u(m,3,k)
         ELSE
            dual_sums(k) = dual_sums(k) + u(m,1,k)
         END IF
      END DO

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Values of the approximations at the crossing of the kinks.
!>
!>  The value of g is hu*hv/(8*pi**2) times the sum over n, m >= 1 of the mixed
!>  derivative of U = Q**(-1/2), Q = a*hv**2*n**2 -+ b*hu*hv*n*m
!>  + c*hu**2*m**2, for both signs, with a, b and c the coefficients of the u,
!>  mixed and v terms of the quadratic form of ga1. The value of k is that of
!>  U = P*Q**(-3/2) with P from those of ga2. Whether the kink of v lies
!>  midway between two nodes is what the context holds, which for nv = 1 is
!>  never.
!>
!>  @param[in] this A @ref kink_context object.
!>  @returns The values of ga1 and of ga1*ga2 for the crossing node, or for
!>           the two nodes on either side of the crossing together.
!-------------------------------------------------------------------------------
      PURE FUNCTION kink_corner(this)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp), DIMENSION(2)           :: kink_corner
      CLASS (kink_context), INTENT(IN) :: this

!  Local Variables
      REAL(dp), DIMENSION(3)           :: q
      REAL(dp), DIMENSION(3)           :: pq

!  Start of executable code
      q = (/ this%g(1,v)*this%h(v)*this%h(v),                                  &
             this%g(2,v)*this%h(u)*this%h(v),                                  &
             this%g(3,v)*this%h(u)*this%h(u) /)
      pq = (/ this%p(1,v)*this%h(v)*this%h(v),                                 &
              this%p(2,v)*this%h(u)*this%h(v),                                 &
              this%p(3,v)*this%h(u)*this%h(u) /)
      kink_corner = dual_sums(q, pq, this%mid(v))
      q(2) = -q(2)
      pq(2) = -pq(2)
      kink_corner = kink_corner + dual_sums(q, pq, this%mid(v))
      kink_corner = this%h(u)*this%h(v)*kink_corner/(8*pi*pi)

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief EXP(-i*t) at the steps t of an angle from the source point.
!>
!>  Sets the phases of the nodes k = 0, ..., n - 1 of the angle to
!>  EXP(-i*h*(k - k0)), k0 the index of the source point.
!>
!>  @param[in,out] this A @ref kink_context object.
!>  @param[in]     n    Number of nodes of the angle.
!>  @param[in]     uv   @ref v for the angle v and @ref u for the angle u.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_phase_table(this, n, uv)

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(INOUT) :: this
      INTEGER, INTENT(IN)                 :: n
      INTEGER, INTENT(IN)                 :: uv

!  Local Variables
      COMPLEX(dp)                         :: wstep
      INTEGER                             :: k0
      INTEGER                             :: k

!  Start of executable code
      k0 = this%kv0
      IF (uv .EQ. u) THEN
         k0 = this%ku0
      END IF
      wstep = CMPLX(COS(this%h(uv)), -SIN(this%h(uv)), dp)
      this%w(k0,uv) = 1.0_dp
      DO k = 1, n - 1
         this%w(MOD(k0 + k, n),uv) = this%w(MOD(k0 + k - 1, n),uv)*wstep
      END DO

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Deconstruct a @ref kink_context object.
!>
!>  Deallocates memory and uninitializes a @ref kink_context object.
!>
!>  @param[in,out] this A @ref kink_context instance.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_destructor(this)

      IMPLICIT NONE

!  Declare Arguments
      TYPE (kink_context), INTENT(INOUT) :: this

!  Start of executable code
      IF (ALLOCATED(this%w)) THEN
         DEALLOCATE(this%w)
      END IF
      IF (ALLOCATED(this%rows)) THEN
         DEALLOCATE(this%rows)
      END IF
      IF (ALLOCATED(this%wrow)) THEN
         DEALLOCATE(this%wrow)
      END IF
      IF (ALLOCATED(this%skept)) THEN
         DEALLOCATE(this%skept)
      END IF
      IF (ALLOCATED(this%m0)) THEN
         DEALLOCATE(this%m0)
      END IF
      IF (ALLOCATED(this%m1)) THEN
         DEALLOCATE(this%m1)
      END IF

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Set the quantities of the values about the kinks for a source point.
!>
!>  @param[in,out] this A @ref kink_context object.
!>  @param[in]     ip   Index of the source point.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_setup(this, ip)

      USE vacmod, ONLY: nu, nv, nuv, nvper, alu, alv, pi2, tanu, guu_b,        &
                        guv_b, gvv_b, auu, auv, avv

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(INOUT) :: this
      INTEGER, INTENT(IN)                 :: ip

!  Local Variables
      INTEGER                             :: nmax
      INTEGER                             :: i

!  Start of executable code
      this%ku0 = (ip - 1)/nv
      this%kv0 = MOD(ip - 1, nv)
      this%iuoff = nuv - nv*this%ku0
      this%ivoff = nuv + 1 - ip
      this%kua = MOD(this%ku0 + nu/2, nu)*nv
      this%kfu = this%ku0 + nu/2 - 1
      this%kfv = this%kv0 + (nv - 2)/2

!  A line of v has the coefficients in the order (uu, uv, vv) and a line of u
!  in the order (vv, uv, uu)
      this%g(:,v) = (/ guu_b(ip), guv_b(ip), gvv_b(ip) /)
      this%p(:,v) = (/ auu(ip), auv(ip), avv(ip) /)
      this%g(:,u) = this%g(3:1:-1,v)
      this%p(:,u) = this%p(3:1:-1,v)

      nmax = MAX(nu, nv, nvper)
      ALLOCATE(this%w(0:nmax - 1,2))
      ALLOCATE(this%rows(nu,2))
      ALLOCATE(this%wrow(nu,2))
      ALLOCATE(this%skept(0:nmax/2,2))
      ALLOCATE(this%m0(2,0:nmax/2,2))
      ALLOCATE(this%m1(2,0:nmax/2,2))
      this%skept = 0.0_dp

      this%h(u) = alu
      this%mid(u) = .FALSE.
      CALL this%steps(nu, guu_b(ip), u)
      CALL this%phase_table(nu, u)
      IF (nv .GT. 1) THEN
         this%h(v) = alv
         this%mid(v) = MOD(nv, 2) .EQ. 1
         CALL this%steps(nv, gvv_b(ip), v)
         CALL this%phase_table(nv, v)
      ELSE
!  The lines of v are the sums over the images, which take the weight 1 alone
         this%h(v) = pi2/nvper
         this%mid(v) = .FALSE.
         CALL this%steps(nvper, gvv_b(ip), v)
         this%rows = 0.0_dp
         DO i = 1, nu
            this%wrow(i,:) = this%weights(tanu(i + this%iuoff), nvper, v)
         END DO
      END IF

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Keep the integrals of a line of the grid that takes its own sums,
!>  for it and the line at the opposite step from the source.
!>
!>  The integrals are kept from the first of the two lines.
!>
!>  @param[in,out] this A @ref kink_context object.
!>  @param[in]     uv   @ref v for a line of v and @ref u for a line of u.
!>  @param[in]     d    Number of steps of the line from the source.
!>  @param[in]     s    Tangent of the other angle on the line.
!>  @param[in]     n    Number of nodes on the line.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_keep(this, uv, d, s, n)

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(INOUT) :: this
      INTEGER, INTENT(IN)                 :: uv
      INTEGER, INTENT(IN)                 :: d
      REAL(dp), INTENT(IN)                :: s
      INTEGER, INTENT(IN)                 :: n

!  Local Variables
      REAL(dp), DIMENSION(2)              :: w

!  Start of executable code
      w = this%weights(s, n, uv)
      IF (w(1) .GT. 0 .AND. this%skept(d,uv) .EQ. 0) THEN
         CALL this%moments(s, uv, d)
         this%skept(d,uv) = s
      END IF

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Integrals of the approximations along a line of the grid, from
!>  those kept by @ref kink_keep.
!>
!>  The integrals of the line at the opposite step from the source are equal
!>  for the weight 1 and conjugate for the weight EXP(-i*t).
!>
!>  @param[in]  this A @ref kink_context object.
!>  @param[in]  uv   @ref v for a line of v and @ref u for a line of u.
!>  @param[in]  d    Number of steps of the line from the source.
!>  @param[in]  s    Tangent of the other angle on the line.
!>  @param[out] m0   Integrals of ga1 and of ga1*ga2 along the line.
!>  @param[out] m1   Integrals of ga1 and of ga1*ga2 times EXP(-i*t).
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_pair(this, uv, d, s, m0, m1)

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(IN)       :: this
      INTEGER, INTENT(IN)                    :: uv
      INTEGER, INTENT(IN)                    :: d
      REAL(dp), INTENT(IN)                   :: s
      REAL(dp), DIMENSION(2), INTENT(OUT)    :: m0
      COMPLEX(dp), DIMENSION(2), INTENT(OUT) :: m1

!  Start of executable code
      m0 = this%m0(:,d,uv)
      IF (s*this%skept(d,uv) .GT. 0) THEN
         m1 = this%m1(:,d,uv)
      ELSE
         m1 = CONJG(this%m1(:,d,uv))
      END IF

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Values of the approximations on the nodes about the kink of a line
!>  of the grid.
!>
!>  The integrals of the line are those kept by @ref kink_keep.
!>
!>  @param[in] this A @ref kink_context object.
!>  @param[in] uv   @ref v for a line of v and @ref u for a line of u.
!>  @param[in] d    Number of steps of the line from the source.
!>  @param[in] s    Tangent of the other angle on the line.
!>  @param[in] f1   ga1 on the nodes of the line.
!>  @param[in] f2   Ratio of ga1*ga2 to ga1 on the nodes of the line.
!>  @returns The values of ga1 and of ga1*ga2 for the nodes about the kink, in
!>           the order of the angle.
!-------------------------------------------------------------------------------
      PURE FUNCTION kink_line_values(this, uv, d, s, f1, f2)

      IMPLICIT NONE

!  Declare Arguments
      REAL(dp), DIMENSION(4,2)           :: kink_line_values
      CLASS (kink_context), INTENT(IN)   :: this
      INTEGER, INTENT(IN)                :: uv
      INTEGER, INTENT(IN)                :: d
      REAL(dp), INTENT(IN)               :: s
      REAL(dp), DIMENSION(:), INTENT(IN) :: f1
      REAL(dp), DIMENSION(:), INTENT(IN) :: f2

!  Local Variables
      REAL(dp), DIMENSION(2)             :: w
      REAL(dp), DIMENSION(2)             :: s0
      REAL(dp), DIMENSION(2)             :: m0
      REAL(dp), DIMENSION(2)             :: x0
      COMPLEX(dp), DIMENSION(2)          :: s1
      COMPLEX(dp), DIMENSION(2)          :: m1
      COMPLEX(dp), DIMENSION(2)          :: x1
      REAL(dp)                           :: fk
      INTEGER                            :: n
      INTEGER                            :: k

!  Start of executable code
      n = SIZE(f1)
      w = this%weights(s, n, uv)
      x0 = 0.0_dp
      x1 = 0.0_dp
      IF (w(1) .GT. 0) THEN
         s0 = 0.0_dp
         s1 = 0.0_dp
         DO k = 1, n
            fk = f1(k)*f2(k)
            s0(1) = s0(1) + f1(k)
            s0(2) = s0(2) + fk
            s1(1) = s1(1) + f1(k)*this%w(k - 1,uv)
            s1(2) = s1(2) + fk*this%w(k - 1,uv)
         END DO
         CALL this%pair(uv, d, s, m0, m1)
         x0 = this%h(uv)*s0 - m0
         x1 = this%h(uv)*s1 - m1
      END IF

      kink_line_values = this%line(s, w, x0, x1, uv)

      END FUNCTION

!-------------------------------------------------------------------------------
!>  @brief Values about the kinks on the grid of one field period.
!>
!>  The nodes about the kink of each line of v and of each line of u take the
!>  values of @ref kink_line, and the node where the kinks cross takes that of
!>  @ref kink_corner.
!>
!>  @param[in,out] this   A @ref kink_context object.
!>  @param[in]     ga1    First analytic approximation on the grid.
!>  @param[in]     ga2    Ratio of the second analytic approximation to the
!>                        first.
!>  @param[in,out] delgr  Difference of the Green's function and ga1.
!>  @param[in,out] delgrp Difference of its normal derivative and ga1*ga2.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_grid(this, ga1, ga2, delgr, delgrp)

      USE vacmod, ONLY: nu, nv, nuv, tanu, tanv

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(INOUT)   :: this
      REAL(dp), DIMENSION(:), INTENT(IN)    :: ga1
      REAL(dp), DIMENSION(:), INTENT(IN)    :: ga2
      REAL(dp), DIMENSION(:), INTENT(INOUT) :: delgr
      REAL(dp), DIMENSION(:), INTENT(INOUT) :: delgrp

!  Local Variables
      REAL(dp), DIMENSION(4,2)              :: value
      REAL(dp), DIMENSION(2)                :: c
      REAL(dp)                              :: s
      INTEGER                               :: ku
      INTEGER                               :: kv
      INTEGER                               :: i0
      INTEGER                               :: i
      INTEGER                               :: k
      INTEGER                               :: d

!  Start of executable code
!  Lines of v, but that on the kink of u
      DO ku = 0, nu - 1
         i0 = ku*nv
         IF (i0 .EQ. this%kua) THEN
            CYCLE
         END IF
         d = MOD(ku - this%ku0 + nu, nu)
         d = MIN(d, nu - d)
         s = tanu(i0 + 1 + this%iuoff)
         CALL this%keep(v, d, s, nv)
         value = this%line_values(v, d, s, ga1(i0 + 1:i0 + nv),                &
                                  ga2(i0 + 1:i0 + nv))
         DO k = 1, 4
            i = i0 + 1 + MOD(this%kfv + k - 1, nv)
            delgr(i) = delgr(i) - value(k,1)
            delgrp(i) = delgrp(i) - value(k,2)
         END DO
      END DO

!  Lines of u, but that on the kink of v
      DO kv = 1, nv
         IF (.NOT.this%mid(v) .AND. kv .EQ. 1 + MOD(this%kfv + 1, nv)) THEN
            CYCLE
         END IF
         d = MOD(kv - 1 - this%kv0 + nv, nv)
         d = MIN(d, nv - d)
         s = tanv(kv + this%ivoff)
         CALL this%keep(u, d, s, nu)
         value = this%line_values(u, d, s, ga1(kv:nuv:nv), ga2(kv:nuv:nv))
         DO k = 1, 3
            i = MOD(this%kfu + k - 1, nu)*nv + kv
            delgr(i) = delgr(i) - value(k,1)
            delgrp(i) = delgrp(i) - value(k,2)
         END DO
      END DO

!  Crossing of the kinks
      c = this%corner()
      IF (this%mid(v)) THEN
         DO k = 1, 2
            i = this%kua + 1 + MOD(this%kfv + k, nv)
            delgr(i) = delgr(i) - c(1)/2
            delgrp(i) = delgrp(i) - c(2)/2
         END DO
      ELSE
         i = this%kua + 1 + MOD(this%kfv + 1, nv)
         delgr(i) = delgr(i) - c(1)
         delgrp(i) = delgrp(i) - c(2)
      END IF

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Values about the kink of u on one image, for nv = 1.
!>
!>  The line of u of the image takes the values of @ref kink_line, unless the
!>  image lies on the kink of v, and the sums over the images of the lines of
!>  v that use them take the terms of the image.
!>
!>  @param[in,out] this   A @ref kink_context object.
!>  @param[in]     kp     Index of the image.
!>  @param[in]     ga1    First analytic approximation on the image.
!>  @param[in]     ga2    Ratio of the second analytic approximation to the
!>                        first.
!>  @param[in,out] delgr  Difference of the Green's function and ga1.
!>  @param[in,out] delgrp Difference of its normal derivative and ga1*ga2.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_image(this, kp, ga1, ga2, delgr, delgrp)

      USE vacmod, ONLY: nu, nvper, tanv

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(INOUT)   :: this
      INTEGER, INTENT(IN)                   :: kp
      REAL(dp), DIMENSION(:), INTENT(IN)    :: ga1
      REAL(dp), DIMENSION(:), INTENT(IN)    :: ga2
      REAL(dp), DIMENSION(:), INTENT(INOUT) :: delgr
      REAL(dp), DIMENSION(:), INTENT(INOUT) :: delgrp

!  Local Variables
      REAL(dp), DIMENSION(4,2)              :: value
      REAL(dp)                              :: s
      INTEGER                               :: i
      INTEGER                               :: k
      INTEGER                               :: d

!  Start of executable code
      IF (2*(kp - 1) .NE. nvper) THEN
         DO i = 1, nu
            IF (this%wrow(i,1) .GT. 0) THEN
               this%rows(i,1) = this%rows(i,1) + ga1(i)
               this%rows(i,2) = this%rows(i,2) + ga1(i)*ga2(i)
            END IF
         END DO

         d = MIN(kp - 1, nvper - kp + 1)
         s = tanv(1 + this%ivoff + 2*nu*(kp - 1))
         CALL this%keep(u, d, s, nu)
         value = this%line_values(u, d, s, ga1, ga2)
         DO k = 1, 3
            i = 1 + MOD(this%kfu + k - 1, nu)
            delgr(i) = delgr(i) - value(k,1)
            delgrp(i) = delgrp(i) - value(k,2)
         END DO
      END IF

      END SUBROUTINE

!-------------------------------------------------------------------------------
!>  @brief Values about the kink of v and at the crossing, for nv = 1.
!>
!>  The lines of v are the sums over the images, for which the modes do not
!>  vary, so each node of u takes the sum of the values of @ref kink_line, and
!>  the node on the kink of u takes the value of @ref kink_corner.
!>
!>  @param[in,out] this   An @ref kink_context object.
!>  @param[in,out] delgr  Difference of the Green's function and ga1.
!>  @param[in,out] delgrp Difference of its normal derivative and ga1*ga2.
!-------------------------------------------------------------------------------
      PURE SUBROUTINE kink_image_sums(this, delgr, delgrp)

      USE vacmod, ONLY: nu, nvper, tanu

      IMPLICIT NONE

!  Declare Arguments
      CLASS (kink_context), INTENT(INOUT)   :: this
      REAL(dp), DIMENSION(:), INTENT(INOUT) :: delgr
      REAL(dp), DIMENSION(:), INTENT(INOUT) :: delgrp

!  Local Variables
      REAL(dp), DIMENSION(4,2)              :: value
      REAL(dp), DIMENSION(2)                :: c
      REAL(dp), DIMENSION(2)                :: m0
      REAL(dp), DIMENSION(2)                :: x0
      COMPLEX(dp), DIMENSION(2)             :: m1
      COMPLEX(dp), DIMENSION(2)             :: x1
      REAL(dp)                              :: s
      INTEGER                               :: i
      INTEGER                               :: d

!  Start of executable code
      x1 = 0.0_dp
      DO i = 1, nu
         IF (i .EQ. this%kua + 1) THEN
            CYCLE
         END IF
         s = tanu(i + this%iuoff)
         x0 = 0.0_dp
         IF (this%wrow(i,1) .GT. 0) THEN
            d = MOD(i - 1 - this%ku0 + nu, nu)
            d = MIN(d, nu - d)
            CALL this%keep(v, d, s, nvper)
            CALL this%pair(v, d, s, m0, m1)
            x0 = this%h(v)*this%rows(i,:) - m0
         END IF
         value = this%line(s, this%wrow(i,:), x0, x1, v)
         delgr(i) = delgr(i) - SUM(value(:,1))
         delgrp(i) = delgrp(i) - SUM(value(:,2))
      END DO

      c = this%corner()
      delgr(this%kua + 1) = delgr(this%kua + 1) - c(1)
      delgrp(this%kua + 1) = delgrp(this%kua + 1) - c(2)

      END SUBROUTINE

      END MODULE

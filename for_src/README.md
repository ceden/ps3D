# Bug fix of the balance after Warn et al. (Nov 2026)

This note describes the changes to the balance after Warn et al. (1995) in
`diag_balance.f90`, `eigenvectors.f90` and `main_module.f90`, and the new
configuration `../for_config/amjads_test.f90`. The changes concern only the rigid
lids (`enable_vertical_boundaries = .true.`). The periodic case is unchanged.

The changes were tested against the nh_simple balance of pyOM3
(`pyOM3/nh_simple/diag_balance.py`), see the last section.


## 1. Eigenvectors at special wavenumbers (`eigenvectors.f90`)

In the interior of the wavenumber space the eigenvectors of the rigid lids
were correct. Three special sets of wavenumbers were wrong or missing.

**Horizontal mean flow, kh = 0.** This flow is an inertial oscillation with
frequency f. `coeff_p_vbc` gives p = 0 there, so the mean flow was never
projected and never slaved. For kz = 0, `omega2_vbc` gave om2 = 0, so the
barotropic mean flow was not a mode at all.

- `omega2_vbc`: om2 = f2_hat instead of 0 when Ksqr = 0.
- `vec_p_vbc`: px = i s/2, py = s^2/2, pz = pb = 0 for kh = 0. This is the
  same as in `vec_p_discrete` for the periodic case.

**Nyquist lines, kx = pi/dx or ky = pi/dy.** On these lines the averaging of
the Coriolis term vanishes (f2_hat = 0). The geostrophic mode was then set
to zero, so the balanced flow on these lines ended up in the residual. The
geostrophic mode is now the non-divergent horizontal flow without b.

- `vec_q_vbc`: qx = exp(i kx dx/2) 2 sin(ky dy/2)/dy,
  qy = -exp(i ky dy/2) 2 sin(kx dx/2)/dx, qz = qb = 0 for s = 0.
- `vec_p_vbc`: p = conjg(q)/k2 with k2 = hat_ksqr(kx) + hat_ksqr(ky),
  through the new functions `px_nyq` and `py_nyq`.

**kz = 0 with kh > 0.** Between rigid lids there are no gravity waves
without vertical structure. `vec_q_vbc` returned a nonzero vector, but p was
zero, so this had no effect. The vector is now set to zero.

The new vectors agree with those of pyOM3 (`nh_simple/diag_balance.py`) at
all these wavenumbers. With the pyOM3 vectors, a single mode in the linear
model (Ro very small, 100 time steps) keeps all its energy in its mode and
propagates with the frequency of `omega2_vbc`.


## 2. The part of b without a mode (`diag_balance.f90`)

No eigenmode represents the horizontal mean of b, b_mean(z), or the vertical
checkerboard of b on the grid of the rigid lids. This part has no dynamics.
`diag_balance_zero_order` dropped it. Two consequences followed.

- Balancing an initial state with u = u0+u1+u2, b = b0+b1+b2 removed
  b_mean(z) from the state.
- In the diagnostics b_mean(z) appeared in the residual.

`diag_balance_zero_order` now also projects the state on all three modes
s = 0, +1, -1 and transforms this projection back. The difference between b
and the b of this projection is added to b0.


## 3. Cut of the slaved wave modes (`diag_balance.f90`, `main_module.f90`)

The series of the balance diverges in the high vertical modes. A wave mode
with vertical wavenumber kz has the frequency N0 kh/kz for a large Burger
number. The balanced flow advects with Ro u kh. The ratio of the two is the
vertical Froude number Ro u kz/N0. The wave mode can only be slaved if this
number is small. In the high vertical modes it is not small, and there the
orders 3 and 4 grow instead of decreasing.

With the new switch `enable_diag_balance_cut` the wave modes are slaved only
for |kz| < N0/(Ro u_rms). u_rms is the rms horizontal velocity of the
geostrophic mode u0, v0.

- `main_module.f90`: new variables `enable_diag_balance_cut` (default
  `.false.`) and `diag_balance_kz_cut`.
- `diag_balance_set_cut` (new): computes u_rms with `mpi_allreduce` and sets
  `diag_balance_kz_cut`. The driver `diag_balance` calls it once after the
  zero order. The cut is then fixed for the whole call, also for the model
  steps in `diag_balance_third_order`.
- `model_nonlin`: with `enable_diag_balance_cut` the existing filter uses
  `diag_balance_kz_cut`. The nonlinear tendencies are set to zero for
  |kz| >= `diag_balance_kz_cut`. Without the switch the old option
  `enable_diag_balance_filter` with `diag_balance_filter_width` works as
  before.

The zero order is not affected by the cut. Above the cut no wave mode is
slaved, and the wave part there stays in the residual.

A configuration that balances its initial state by calling the orders
itself must call `diag_balance_set_cut` after `diag_balance_zero_order`,
as `../for_config/amjads_test.f90` does.


## 4. The configuration `../for_config/amjads_test.f90`

Two unstable balanced jets with a random gravity wave field (scaled GM
spectrum), in the scaled equations (Ro = 0.3, dsqr = 0.2^2, f0 = N0 = 1).

- `fac = 1` gives 100 x 100 x 20 with dt = 0.01, `fac = 5` gives
  500 x 500 x 100 with dt = 0.002.
- b is the analytic thermal wind of u = U(x,y) cos(pi z/Lz),
  b = f0 pi/Lz sin(pi z/Lz) times U integrated in y. The horizontal mean of
  this b is removed. It depends only on where the integration in y starts,
  and it would change the background stratification by up to about 30 %.
- The perturbation of the jets has the amplitude 0.05.
- The initial state is balanced to second order with the cut, then the
  waves are added.
- The waves use the eigenvectors of the rigid lids (`coeff_p`, `vec_q`).
  Before, they used the periodic eigenvectors (`coeff_p_discrete`,
  `vec_q_discrete`). With those, 15 % of the wave energy went into the
  geostrophic mode and the waves s = +1 and s = -1 were mixed.
- The random seed is the last command-line argument,
  `mpirun -np 2 ./amjads_test.x 1 2 <seed>`.


## 5. Test against pyOM3

`amjads_test.f90` with `fac = 1` was run to t = 16 on two processes, without and
with waves. The pyOM3 counterpart is `setups/simple/jets_waves_nh1.py`
(nh_simple with `init_balance(slave_modes='auto')`).

The norm of the residual is 2|S - S_bal|^2/(|S|^2 + |S_bal|^2), with S the
model state and S_bal the state balanced up to the given order.

Without waves:

| t  | ps3D order 0 | 1 | 2 | 3 | pyOM3 order 0 | 1 | 2 | 3 |
|----|---|---|---|---|---|---|---|---|
| 0  | 1.31e-4 | 1.71e-5 | 6.4e-10 | 2.26e-6 | 1.31e-4 | 1.70e-5 | 6.3e-10 | 2.26e-6 |
| 8  | 5.59e-4 | 7.17e-5 | 1.53e-5 | 7.83e-6 | 5.57e-4 | 7.15e-5 | 1.53e-5 | 7.71e-6 |
| 16 | 3.72e-3 | 3.92e-4 | 1.80e-4 | 1.48e-4 | 3.71e-3 | 3.89e-4 | 1.78e-4 | 1.41e-4 |

- The model states of ps3D and pyOM3 differ by 1e-6 (squared, relative)
  after t = 16.
- Both codes slave the same 7 of 20 vertical modes (|kz| < 21.05).
- The orders 0 to 2 agree to 2 to 3 digits. The order 3 differs by up to
  5 %, because pyOM3 includes the damping correction of Eden et al. (2019,
  their Eq. 27) and ps3D does not.

With waves the random phases differ between the codes. The residual stays
at the level of the waves (7.2e-3 in ps3D, 7.3e-3 in pyOM3) and decreases
from order 0 to order 3 in both codes. In pyOM3 without the cut, the orders
3 and 4 diverge in this configuration already at t = 2.

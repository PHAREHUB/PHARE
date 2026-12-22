
Ion-ion collisions
==================

By default PHARE solves the Vlasov equation for each ion population. Coulomb collisions
between ions can be added: the Landau-Fokker-Planck collision operator is then sampled by
binary Monte-Carlo collisions between the macro-ions of each cell, as in Takizuka & Abe (1977)
and Nanbu (1997). Electron-ion collisions are not modelled; the fluid electrons only feel a
resistivity, see the Ohm's law terms.

.. code-block:: python

    sim = ph.Simulation(
        ...,
        collisions={"nu0": ph.collision_nu0(n0_cm3=5.0, B0_nT=5.0, coulomb_log=20.0)},
    )


Normalization
-------------

In PHARE units (time in :math:`\Omega_p^{-1}`, velocities in :math:`V_A`, densities in
:math:`n_0`, masses in :math:`m_p`, charges in :math:`e`), every ion-ion collision rate is
proportional to the single dimensionless number

.. math::

   \nu_0 = \ln\Lambda\, \frac{e^4 n_0}{4\pi\varepsilon_0^2 m_p^2 V_A^3 \Omega_p}
         = \ln\Lambda\, \frac{(c/V_A)^4}{4\pi n_0 d_i^3}

which is the ``nu0`` key. ``collision_nu0`` computes it from :math:`n_0`, :math:`B_0` and the
Coulomb logarithm, taken constant. In the solar wind at 1 AU (:math:`n_0 = 5` cm\ :sup:`-3`,
:math:`B_0 = 5` nT), :math:`\nu_0/\ln\Lambda = 2.15\times 10^{-8}`: collisions are negligible
there, and ``nu0`` is usually set larger to model a collisional regime. The ion-ion Coulomb
logarithm of the NRL formulary is about 25 in the solar wind and 30 to 36 in hot magnetospheric
plasmas; the binary collision model needs :math:`\ln\Lambda \gg 1`.


Choosing ``nu0``
----------------

A collisional regime is easier to state as a collision time or a mean free path. Braginskii's
ion collision time, in PHARE units (:math:`T = m v_{th}^2` per direction, in :math:`m_p V_A^2`),
is

.. math::

   \Omega_p \tau_i = 3\sqrt{\pi}\,
                      \frac{T^{3/2} m^{1/2}}{\nu_0\, n\, Z^4}
                    \approx 5.32\, \frac{T^{3/2} m^{1/2}}{\nu_0\, n\, Z^4},
   \qquad
   \frac{\lambda_\mathrm{mfp}}{d_i} = \sqrt{\frac{T}{m}}\; \Omega_p \tau_i .

For example, protons at :math:`n = 1` and :math:`T = 0.1` have a mean free path of
:math:`10\, d_i` for :math:`\nu_0 = 5.32\times 10^{-3}`. A small temperature anisotropy
decays as :math:`e^{-t/(0.83\,\tau_i)}` (the NRL isotropization rate for a small anisotropy). For one species
the accuracy warning below, :math:`s_{th} > 0.02`, means :math:`\Delta t > \tau_i/380`: it only constrains strongly
collisional set-ups, :math:`\Omega_p\tau_i \lesssim 1`.


Algorithm
---------

Collisions act on the domain particles of each cell, between the particle push and the moment
deposit of the corrector step, so they change velocities only, every ``every`` time steps of
each AMR level, with that level's time step. Coarse cells covered by a finer level are collided
too: their particles feed the finer level's border and new refined regions. The level ghost
particles of a refined level, copies of coarse particles around its border, are not collided
during the level's substeps: they come from the coarser level, collided at its own cadence.
A collision at step :math:`j` covers the steps :math:`j` to :math:`j + \mathtt{every} - 1`, so a
run whose number of steps is not a multiple of ``every`` collides for up to
:math:`(\mathtt{every} - 1)\,\Delta t` more than it lasts.

1. Populations with the same mass and charge form one species group.
2. Particles are paired within each group (consecutive particles of a random order, an odd group
   starting with a three-particle triangle at half strength) and between each pair of groups
   (every particle of the larger group meets one of the smaller, used in turn).
3. A pair of relative speed :math:`u` and reduced mass :math:`m_{ab}` is deflected according to
   the scattering parameter

   .. math::

      s = \nu_0 \frac{(Z_a Z_b)^2\, n_\mathrm{eff}\, \Delta t}{m_{ab}^2\, u^3}

   with Nanbu's cumulative law (default, ``"nanbu"``, using the fit of Pérez et al. 2012),
   or Takizuka & Abe's gaussian (``"takizuka_abe"``), less accurate at a given time step and kept
   as a cross-check. Between groups, :math:`n_\mathrm{eff}` is the density of the other group.
   Within a group it is the density of the other particles of the cell, times
   :math:`N/(N-1)` with :math:`N = (\sum w)^2/\sum w^2` the effective number of particles of
   the group in the cell. Collisions keep the momentum of each cell, so the part of the
   anisotropy carried by the cell's mean velocity, a fraction :math:`1/N` of it, does not
   relax; without the factor, a plasma whose particles change cells, as they do
   :math:`\lambda_\mathrm{mfp}/\Delta x` times per collision time, would relax at
   :math:`(N-1)/N` of the rate, 0.86 at 7 particles per cell. With it, the rate does not depend
   on the number of particles per cell; in cells that keep their particles
   (:math:`\lambda_\mathrm{mfp} \lesssim \Delta x`), it is up to :math:`N/(N-1)` too fast in
   principle (17 % at 7 particles per cell); measured 7 % at 7, the slower relaxation of a closed
   cell offsetting part of it, and below 1 % from 33 on. The factor is capped at 2, its value for
   two equal weights, as in a cell where one particle holds most of the weight it would only
   saturate the deflections of the others.
4. Macro-particles of unequal weights: populations of one species with different densities,
   density gradients, and the non-default refinement splits (the default ones, 2 children in
   1D, 4 in 2D and 6 in 3D, give equal weights; others do not, e.g. 3 children in 1D give 1:2, 9
   in 2D 4:2:1, 16 in 2D 9:3:1, 27 in 3D 8:4:2:1). :math:`n_\mathrm{eff}` uses the larger
   weight of the pair and each partner is deflected with the probability
   :math:`w_\mathrm{other}/w_\mathrm{max}` (Higginson et al. 2020, in the form of Angus et al.
   2025). This conserves momentum and energy on average only:
   on the collision operator alone, particles not moving between cells, the rms change of a
   cell's energy over 10 collision times is 12 % at 100 particles per cell with weights 1 and
   1/2, and 26 % with weights over two decades. ``exact_conservation`` (default on) restores both
   in each cell, for each species group and each pair of groups, by one map of the velocities,
   :math:`\mathbf v \leftarrow \mathbf V_\mathrm{before} + \alpha\,(\mathbf v -
   \mathbf V_\mathrm{after})`, with :math:`\mathbf V` the centre of mass velocity and
   :math:`\alpha^2` the ratio of the energies in the centre of mass frame before and after the
   collisions. Angus et al. 2025 (Sec. 4 to 6) instead correct the heaviest particles first,
   which they argue disturbs the distribution least. Implemented here (zero-angle exchanges of
   at most 5 % of a pair's relative energy, partners in weight order) and measured against
   equal weights, which need no fix, that correction fattens the tails of the distribution, the
   more so at smaller time steps; with at most 0.5 % per exchange the tails fatten less, but at
   100 particles per cell with weights over two decades the energy is no longer restored. PHARE
   therefore uses the map (see Limitations).

The random draws are functions of the seed, the level, the time step, the cell and the
particles, so they do not depend on the domain decomposition, and for bitwise identical particles
a restart replays them.
Runs on different numbers of MPI ranks still differ at round-off in the moments, which changes
the pairing: they are different statistical realizations of the same plasma.


Accuracy and cost
-----------------

Binary collisions converge to the Landau operator as :math:`\Delta t \to 0`. On the
isotropization of a bi-Maxwellian, the rate error is roughly :math:`0.2\sqrt{s_{th}}` for
Nanbu's law, with :math:`s_{th}` the value of :math:`s` at the thermal relative speed; about
1.5 times that for Takizuka & Abe, and twice that (:math:`0.43\sqrt{s_{th}}`) with weights
spread over two decades. Measured between :math:`s_{th} = 0.02` and :math:`0.3`, the rates are
always too slow; the error falls like :math:`\sqrt{s_{th}}` with equal weights and like
:math:`\Delta t^{0.6}` to :math:`\Delta t^{0.7}` with weights spread over two decades. Below
:math:`s_{th} = 0.02` it stays at about 2.5 % of the NRL rate down to :math:`s_{th} = 0.005`, a
floor most likely due to the reference, which assumes the distribution stays bi-Maxwellian. A
warning is printed at initialization above :math:`s_{th} = 0.02` (about 3%).
``every`` multiplies :math:`s`, so it divides the cost by ``every`` and multiplies the error by
about :math:`\sqrt{\mathtt{every}}`. During the run, a second warning is printed once if more
than 1% of the pairs reach :math:`s > 1`, which for Maxwellians happens around
:math:`s_{th} \approx 0.04`.

Collisions add noise to the fields. In a 1D Maxwellian plasma (64 cells, 100 particles per cell,
:math:`\beta_i = 0.18`, 100 :math:`\Omega_p^{-1}`, 4 seeds per case, mean ± standard error), the
energy of the transverse magnetic fluctuations is unchanged at :math:`\nu_0 = 0.005`
(1.00 ± 0.06 times that without collisions) and grows by 15 ± 11 % at :math:`\nu_0 = 0.02`
and 31 ± 10 % at :math:`\nu_0 = 0.1` (:math:`\Omega_p \tau_i \approx 1.4`). On the coarse
nodes within 3 cells of :math:`x = 4.8` and :math:`8\,d_i`, collisions at :math:`\nu_0 = 0.1`
multiply the energy of the transverse electric field by 2.6 ± 0.2 without refinement.
Refining the cells between them doubles it without collisions (2.0 ± 0.4), and collisions then
multiply it by 2.9 ± 0.4. Without refinement the ion temperature stays within 0.2 % of its
initial value; at :math:`\nu_0 = 0.1` the ions end 0.22 ± 0.07 % colder than without
collisions. With refinement and :math:`\nu_0 = 0.1`, the coarse-level ions heat by
1.15 ± 0.12 % (0.15 ± 0.08 % without collisions). Colliding only the fine level heats them as
much (1.47 ± 0.14 %, measured with a temporary switch), colliding only the coarse level too
(1.32 ± 0.10 %): the heating comes from the fields, not from the collisions of the coarse ions.
Under the fine level, coarse ions partly feel the field noise of the fine particles (the
coarsened fine E). The likely reason is that without collisions both levels hold nearly the
same particles, while collisions make the two sets independent, so that the coarse ions are
heated by noise they did not make; a simplified two-level model shows this behaviour. The
larger field noise with collisions is not ruled out as a cause. No heating from placing the collisions after the push was detected in the
unrefined runs; the expected effect (Vay et al. 2025, for explicit PIC) is about
:math:`10^{-4}` of the energy over the runs tried, below their noise. The runs are
``validation/scripts/collisions_noise.py`` (registered in ``run_doc_runs.py``), their results
``validation/data/collisions_noise_*.txt``.

A collision step costs about 60 ns per particle (90 ns with two species), whatever the
dimension: about 2.5 particle pushes in 1D, less than one in 2D and 3D. ``every`` larger than 1
divides that cost.


Limitations
-----------

The Coulomb logarithm is a constant. Collisions require a constant time step, and act on hybrid
levels only, not on MHD levels. Electron-ion collisions are not modelled: ``nu0`` does not set
the resistivity of Ohm's law, which must be chosen consistently by the user.
With refinement, collisions make the coarse-level ions heat: about 1 % on average over level 0
in 100 :math:`\Omega_p^{-1}`, with a quarter of the domain refined,
:math:`\Omega_p \tau_i \approx 1.4` and 100 particles per cell (see Accuracy and cost).

The default refinement splits give equal weights, and nothing in this paragraph concerns them.
Unequal weights (see the Algorithm) carry two effects of the finite number of particles per cell
(ppc). They were measured on the collision operator alone, without fields, with the particles
moved at random among the cells after every step as when they cross many cells per collision time
(48 samplings, 10 collision times), against the same plasma with equal weights, for the weights
of the 1D split into 3 (1 and 1/2), the 2D split into 16 (9, 3 and 1) and a log-uniform spread
over two decades:

- With ``exact_conservation``, heavy macro-particles of a species end colder than light ones, by
  about 1.6 %, 3 % and 6 % of the temperature at 100 particles per cell for the three spreads,
  and less than 0.3 %, 0.3 % and 0.7 % at 1000, independent of the time step. The kurtosis of the
  distribution exceeds that of equal weights by about 0.01, 0.025 and 0.05 at 100 particles per
  cell, mostly in the lighter macro-particles, and by less than 0.006 at 1000. Without the fix
  there is no such bias, but the energy of each cell random-walks (see the Algorithm). Without
  collisions, a 1D PHARE run left light macro-particles (weights 1 and 1/10, 100 per cell) about
  1 % hotter than heavy ones after :math:`10\,\Omega_p^{-1}`, the same direction, at the noise
  level of that measurement (Lehe et al. 2026 describe this effect of PIC).
- With very few particles per cell, the fix slows the relaxation. Relative to 129 particles per
  cell, isotropization runs at 0.97, 0.955 and 0.83 at 7 particles per cell for the three
  spreads, and within about 2 % from 33 particles per cell on.


References
----------

- Takizuka T., Abe H. (1977), J. Comput. Phys. 25, 205, doi:10.1016/0021-9991(77)90099-7
- Nanbu K. (1997), Phys. Rev. E 55, 4642, doi:10.1103/PhysRevE.55.4642
- Pérez F. et al. (2012), Phys. Plasmas 19, 083104, doi:10.1063/1.4742167
- Higginson D. P., Holod I., Link A. (2020), J. Comput. Phys. 413, 109450,
  doi:10.1016/j.jcp.2020.109450
- Angus J. R., Fu Y., Geyko V., Grote D., Larson D. (2025), J. Comput. Phys. 113927,
  doi:10.1016/j.jcp.2025.113927
- Lehe R. et al. (2026), Macroparticles with different weights relax to different temperatures
  in Particle-In-Cell simulations, arXiv:2608.23894
- Vay J.-L. et al. (2025), Phys. Rev. E 111, 025306, doi:10.1103/PhysRevE.111.025306
- Wang C. et al. (2008), J. Comput. Phys. 227, 4308, doi:10.1016/j.jcp.2007.12.027

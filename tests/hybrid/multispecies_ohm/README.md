# Multi-Species Hybrid Ohm's Law Tests

Unit/regression tests locking in the separation of charge-weighted moments
(`rho_q = sum q_s n_s`, `J_i = sum q_s n_s u_s`) and mass density
(`rho_m = sum m_s n_s`) in the hybrid PIC generalized Ohm's law:

- **`convection`**: Equal-number-density `H+` (`m=1, u_x=+200 km/s`) + `O+`
  (`m=16, u_x=0`) mixture in uniform `B_z`. Checks `E_y = U_q B_z = 0.5 u_0 B_z`
  (within 5%) rather than mass-averaged `U_m B_z = u_0 B_z / 17`.
- **`ambipolar`**: Pure `O+` (`m=16, q=1`) isothermal ion-acoustic wave
  (`B = 0, gamma_e = 1, Te = 417.6 eV`). Checks both the initial ambipolar field
  amplitude `|E_x| = Te * pert * k_x` (independent of `m_i`, within 10%) and
  the oscillation frequency `omega = k_x sqrt(Te / m_i)` (within 10%).
- **`whistler`**: Pure `O+` (`m=16, q=1`) parallel right-hand whistler wave
  (`Hall = T, Te = 0, velKick = F, isAutoSubcycle = T`). Checks the measured
  frequency of `By + i Bz` matches the heavy-ion Hall dispersion
  `omega = 0.5 * (w_H + sqrt(w_H^2 + 4 k^2 v_A^2))` with
  `w_H = k^2 B_0 / (4 pi rho_q)` and `v_A^2 = B_0^2 / (4 pi rho_m)` (within 10%).

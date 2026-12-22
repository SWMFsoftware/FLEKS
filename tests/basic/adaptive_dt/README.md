# Adaptive Timestep Control Test (`tests/adaptive_dt`)

2D magnetized semi-implicit full-PIC test (`32x16x1`, `m_i/m_e = 25`,
`ratioDivC2C = 0.0`) containing a dense cold plasma half (`n = 5 /cc`) in
pressure balance with a tenuous hot-electron cavity (`n = 0.05 /cc`,
`v_th,e ~ 3.35 c'`).

- **`PARAM.in`** (`adaptive_dt`): Uses default standalone `dtMode = auto`
  (physics- and solver-based adaptive timestep control), maintaining
  `c'*dt/dx >= 0.8` without being throttled by the `v_th,e > c'` cavity while
  preserving tight total energy conservation.
- **`PARAM.in.legacy`** (`adaptive_dt_legacy`): Explicitly selects
  `dtMode = legacy` (maximum thermal speed control), demonstrating the
  sub-explicit `c'*dt/dx < 0.35` throttling that physics mode eliminates.

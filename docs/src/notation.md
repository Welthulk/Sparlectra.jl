# Notation

The chapters of this manual use the symbols below. A chapter that needs
a symbol of its own defines it where it first appears.

## Complex quantities

| Item | Written | Example |
|---|---|---|
| imaginary unit | $j$ | $V = \lvert V \rvert e^{j\theta}$ |
| complex quantity | plain letter, no underline or arrow | $V$, $I$, $S$, $y_s$, $\tau$ |
| magnitude | $\lvert V \rvert$ (code: `abs`, column `Vm`) | $\lvert V_i \rvert$ |
| angle | $\arg V$ (code: `angle`, column `Va` in degrees) | $\theta_i = \arg V_i$ |
| conjugate | overline, $\overline{V}$ (code: `conj`) | $S = V \, \overline{I}$ |
| real and imaginary part | $\mathrm{Re}\{\cdot\}$, $\mathrm{Im}\{\cdot\}$ | $S = P + jQ$, $P = \mathrm{Re}\{S\}$ |

## Matrices, vectors and their elements

- Matrices are upper-case letters: $Y$ (bus admittance matrix, Y-bus),
  $J$ (power-flow Jacobian), $H$ (measurement Jacobian), $W$ (weighting
  matrix), $G = H^T W H$ (gain matrix), $\Omega$ (residual covariance).
- Vectors are lower-case letters: $x$ (state), $z$ (measurements),
  $h(x)$ (measurement functions), $r = z - h(x)$ (residuals). Where a
  vector is a set of bus quantities it keeps the letter of the quantity:
  $V$ is the vector of bus voltages, $V_i$ its element.
- Elements carry indices: $Y_{ik}$ is the entry in row $i$ and column $k$,
  $x_k$ the $k$-th state, $\Omega_{ii}$ a diagonal entry. Bus indices are
  $i$ and $k$; the slack bus is not a separate symbol.
- The symbol $\mathrm{diag}(a_1, \ldots, a_m)$ is the diagonal matrix with these
  entries; $A^T$ the transpose.
- Inline code (`x = [θ; Vm]`) shows the same quantities in the spelling of
  the source and of the result columns.

## Bus quantities

| Symbol | Meaning |
|---|---|
| $V_i$ | complex bus voltage, per unit |
| $\lvert V_i \rvert$, $\theta_i$ | voltage magnitude and angle of bus $i$ |
| $S_i = P_i + jQ_i$ | net injection into the network at bus $i$ |
| $V_n$, $U_n$ | nominal voltage of a bus in kV (`vn_kV`) |

## Branch and pi equivalent

The [Branch Model](branchmodel.md) defines the branch quantities:

| Symbol | Meaning |
|---|---|
| $N = n_1/n_2$ | nominal winding ratio, real |
| $\tau = \lvert \tau \rvert e^{j\varphi}$ | complex ratio in per unit at the from terminal |
| $\lvert \tau \rvert$ | off-nominal ratio (`tap_ratio`, MATPOWER `TAP`) |
| $\varphi$ | phase shift of the ratio (`phase_shift_deg`, MATPOWER `SHIFT`) |
| $r$, $x$, $g$, $b$ | series resistance and reactance, shunt conductance and susceptance of a branch, per unit |
| $y_s = 1/(r + jx)$ | series admittance |
| $y_{0,f}$, $y_{0,t}$ | shunt arms at the from and to terminal, $y_{0,f} + y_{0,t} = y_{sh} = g + jb$ |
| $Y_{ff}$, $Y_{ft}$, $Y_{tf}$, $Y_{tt}$ | entries of the branch admittance matrix |
| $\psi$ | winding connection angle of an asymmetrical phase tap changer |
| $X(\alpha)$ | reactance of a phase-shifting transformer as a function of its tap angle $\alpha$ |

Lower-case $y$ is an element admittance, upper-case $Y$ an entry of an
admittance matrix. The symbol $\alpha$ is also the reference-angle offset
of the PMU measurements in the state estimation; the chapter says which
one is meant.

## Short circuit

The [Short-Circuit Analysis](short_circuit.md) uses the letters of IEC 60909.
Impedances of equipment and $Z_k$ are in ohm, the matrix $Y_{sc}$ is in per
unit. In $I_k''$, $S_k''$ and $Z_k$ the index k means short circuit, in $U_r$
and $S_r$ the index r means rated; neither is a bus number.

| Symbol | Meaning |
|---|---|
| $I_k''$, $S_k''$ | initial symmetrical short-circuit current in kA and power in MVA |
| $i_p$, $\kappa$ | peak current in kA and peak factor |
| $c$ | voltage factor of the equivalent voltage source |
| $Z_k$ | impedance seen from the fault, $Z_{ii}$ of the inverse of $Y_{sc}$ |
| $Z_Q$, $Z_T$, $Z_L$, $Z_G$, $Z_M$ | impedance of feeder, transformer, line, generator and motor |
| $x''_d$, $X''_d$ | subtransient reactance in per unit of the machine and in ohm |
| $I_{sk}$, $k_c$ | fault current of a converter in kA and its multiple of the rated current |
| $I_{LR}$, $I_{rM}$ | locked-rotor and rated current of a motor |
| $R_G$ | resistance of a generator, a share of $X''_d$ set by the standard |
| $U_r$, $S_r$ | rated voltage and power of a unit, with a letter for its kind ($S_{rM}$) |

## Per unit and physical quantities

- Voltages, admittances and impedances in formulas are per unit unless a
  unit is given. Power is per unit inside the solvers and MW, MVAr, MVA at
  the interfaces (results, measurements, files).
- The power base is $S_{base}$ (`net.baseMVA`, MVA). The voltage base of a
  bus is its nominal voltage $V_n$ in kV, so $P_{MW} = P_{pu} \,
  S_{base}$, and the current base is $I_{base} = 1000 \, S_{base} /
  (\sqrt{3} \, V_n)$ in A.
- A physical quantity carries its unit in the text or the name: `p_mw`,
  `vn_kV`, current measurements in A, angles in degrees at interfaces and
  in radians inside formulas.
- Shunt quantities of a bus (MATPOWER `Gs`, `Bs`) are written $G$, $B$;
  branch parameters lower case as above.

## Sign conventions

- Bus injections $S_i$ count positive into the network (generator
  reference arrow system): generation positive, load negative.
- Branch flows $S_{ft}$ count positive from the bus into the branch at the
  measured end.
- A shunt draws $S_{sh} = \lvert V \rvert^2 \, \overline{y_{sh}}$ (load
  reference arrow system). With $y_{sh} = G + jB$, $Q_{sh} = -B
  \lvert V \rvert^2$: a capacitive shunt has $B > 0$ and draws negative
  reactive power (it supplies reactive power), a reactor has $B < 0$.

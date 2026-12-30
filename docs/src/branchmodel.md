# Network Branch and Transformer Model

Branches, transformers and phase-shifting transformers (PSTs) share one
four-terminal equivalent circuit. Typed tap-changer models feed it, an
outer-loop control regulates taps, and the models map onto the ENTSO-E
CGMES data model. Symbols follow the [Notation](notation.md) page.

## 1. Common branch model

Each branch uses the same four-terminal model: an ideal transformer with
the complex ratio $\tau$ at the from terminal, followed by the series
admittance $y_s$, with a shunt arm at each terminal. Three quantities
describe the ratio:

```math
N = \frac{n_1}{n_2} = \frac{U_{r,1}}{U_{r,2}}, \qquad
\tau = \lvert \tau \rvert \, e^{j\varphi}, \qquad
\lvert \tau \rvert = \frac{N}{U_{b,1} / U_{b,2}} \, k_{tap}
```

- The value $N$ is the nominal ratio of the windings, real, from the rated winding
  voltages $U_{r,1}$, $U_{r,2}$ of the from and to winding. It does not
  enter the stamp directly, only through $\lvert \tau \rvert$.
- The value $\tau$ is the complex ratio in per unit. Its magnitude $\lvert \tau \rvert$
  is the off-nominal ratio on the bus base voltages $U_{b,1}$, $U_{b,2}$
  times the correction $k_{tap}$ of a ratio tap changer at its step (1 at
  the neutral step), stored as `Branch.tap_ratio` (MATPOWER `TAP`). Its
  angle $\varphi$ is the phase shift, stored as `Branch.phase_shift_deg`
  (MATPOWER `SHIFT`). `calcBranchRatio` returns
  $\tau$; a line has $\tau = 1$.
- The value $y_s = 1/(r + jx)$ is the series admittance from the series resistance
  $r$ and reactance $x$ in per unit on the to-side base.

The CGMES importer sets $\lvert \tau \rvert = (U_{r,f}/U_{r,t}) /
(U_{n,f}/U_{n,t})$ with the rated voltages of the transformer ends and the
nominal voltages of their buses; the correction of a tap changer on the
from end multiplies it, the correction of an end-2 tap changer on a
transformer tapped on both ends divides it.

The branch admittance matrix $Y_{br}$ is:

```math
Y_{br} = \begin{bmatrix}
    Y_{ff} & Y_{ft} \\
    Y_{tf} & Y_{tt}
\end{bmatrix}
= \begin{bmatrix}
    \frac{y_s + y_{0,f}}{\lvert \tau \rvert^2} &
    -\frac{y_s}{\overline{\tau}} \\
    -\frac{y_s}{\tau} &
    y_s + y_{0,t}
\end{bmatrix}
```

with $y_{0,f}$, $y_{0,t}$ the shunt arms at the from and to terminal
(conductance $g$, susceptance $b$):

```math
y_{0,f} = g_f + jb_f, \qquad y_{0,t} = g_t + jb_t, \qquad
y_{sh} = y_{0,f} + y_{0,t} = g + jb
```

The branch stores the two arms (`g_from_pu`, `b_from_pu`, `g_to_pu`,
`b_to_pu`) and the totals `g_pu`, `b_pu` as their sums. MATPOWER and the
symmetric pi are the case $y_{0,f} = y_{0,t} = (g + jb)/2$, which every
builder produces when given totals only; the from arm sits behind the
ideal transformer, so a transformer whose magnetizing admittance belongs to
one side keeps it there (see
[Where the magnetizing admittance sits](@ref magnetizing_placement)).

A pure ratio tap changer moves $\lvert \tau \rvert$, a pure phase shifter
$\varphi$, a combined regulator (German *Schrägregler*) both.

### Circuit diagram

![Equivalent circuit of a branch: ideal transformer at the from terminal, then the pi section with the series admittance and the two shunt arms](assets/branch_pi_model.svg)

### [Which side carries the tap](@id tap_side)

The ideal transformer, and with it every tap changer of the branch, sits
at the **from** terminal, ahead of the series impedance; $r$, $x$ and the
to arm are on the to-side base. Which winding that is (high or low
voltage side) depends on how the branch is built, not on the voltage
level:

- MATPOWER: the from bus of the branch row, by the format's definition.
- CGMES: the end that carries the tap changers becomes the from side; a
  two-winding transformer with tap changers only on end 2 is built from
  end 2 to end 1. With tap changers on both ends end 1 stays the from side,
  the end-2 correction enters the same ratio and the import writes a
  notice. A three-winding leg with a tap changer runs from its bus to the
  star point.
- UCTE: node 2 carries the regulation by the format's definition and becomes
  the from side; the branch runs from node 2 to node 1.
- DTF: the from node of the branch card.
- Typed models (`addPIModelTrafo!`, SCF `tap_changer_models`): the
  resolver writes the ratio of the model winding onto the branch, which
  applies it at the from terminal; `fromBus` of the builder decides the
  side.

![The same transformer from the high voltage side, impedance z behind the tap, and from the low voltage side, impedance z times the square of the ratio](assets/branch_tap_side.svg)

**What follows from it.** Both pictures are the same transformer and give the
same voltages and flows, but only when the impedance is converted along with
the ratio:

```math
\tau' = \frac{1}{\tau}, \qquad z' = \lvert \tau \rvert^2 z
```

The importers do this. It matters when you turn a branch around by hand or
compare with another program:

- **Impedance.** Taking $z$ over unchanged makes the impedance wrong by
  $\lvert \tau \rvert^2$, at a ratio of 1.1 by 21 %. Voltage drop, losses and
  short-circuit current are then wrong as well. At $\tau = 1$ nobody notices.
- **Direction of the tap.** A larger $\lvert \tau \rvert$ lowers the to
  voltage. With the tap on the high voltage side it lowers the low voltage, with
  the tap on the low voltage side it raises it.
- **Phase shift.** Turning the branch flips the sign of $\varphi$.
- **Results.** `from` and `to` swap in the result tables. A CGMES transformer
  with its tap changer on end 2 shows the flow of end 2 under `from`, a UCTE
  transformer always shows node 2 there.
- **Shunt arm.** The from arm lies behind the tap, the bus sees it divided by
  $\lvert \tau \rvert^2$.

The low voltage of a 110/20 kV transformer (40 MVA, $u_k$ = 12 %) with
32 MW and 16 MVAr, the high voltage held at 1.0 pu:

| $\tau$ on the high voltage side | Either side, $z$ converted | Turned around, $z$ not converted |
|---|---|---|
| 0.9 | 1.0584 pu | 1.0441 pu |
| 1.0 | 0.9396 pu | 0.9396 pu |
| 1.1 | 0.8403 pu | 0.8542 pu |

### Sign and conjugation convention

The stamped entries (`calcAdmittance`) are the matrix above:

```math
\begin{aligned}
Y_{ff} &= \frac{y_s + y_{0,f}}{\lvert \tau \rvert^2} \\
Y_{ft} &= -\frac{y_s}{\overline{\tau}} \\
Y_{tf} &= -\frac{y_s}{\tau} \\
Y_{tt} &= y_s + y_{0,t}
\end{aligned}
```

With the symmetric split both arms are $y_{sh}/2$ and the entries are the
classic MATPOWER stamp. At no load and without shunt arms the to voltage
is $V_t = V_f / \tau$: a larger $\lvert \tau \rvert$ lowers the to-side
voltage, a positive $\varphi$ lets it lag.

Reversing a PST with $\lvert \tau \rvert = 1$ is electrically a sign flip
of $\varphi$; with an off-nominal ratio, reversing the orientation also
moves the ratio tap and is not a pure sign change.

### [Long lines and cables](@id long_lines)

The pi circuit puts the whole impedance in one place and half of the
charging at each end. On a long line voltage and current change along the
way like a wave, and that pi circuit is off:

| 380 kV overhead line | 100 km | 300 km | 600 km |
|---|---|---|---|
| reactance too large by | 0.2 % | 1.7 % | 7.0 % |
| charging too small by | 0.1 % | 0.8 % | 3.4 % |

A cable is electrically about three times as long as an overhead line of
the same length. A line marked as distributed is computed with the pi
circuit that is exact at both ends, from its total impedance `z` and
charging admittance `y`:

```math
z' = z \, \frac{\sinh \gamma l}{\gamma l}, \qquad
y' = y \, \frac{\tanh (\gamma l / 2)}{\gamma l / 2}, \qquad
\gamma l = \sqrt{z \, y}
```

The case file keeps the total values of the line and carries the mark:

```json
"extra": { "298": { "name": "Lindmoor_Falkkamp", "line_model": "distributed" } }
```

In Julia it is `set_line_model!(net, branch, :distributed)`.
`long_line_data` gives the electrical length, the surge impedance and the
natural load of a line, `long_line_voltage` the voltage along it. Below the
natural load the highest voltage is inside the line, where no bus shows it:

![Voltage along the 600 km line of sp_case188: 1.02 pu and 0.997 pu at the two buses, 1.063 pu at 270 km](assets/long_line_voltage.svg)

The exports to MATPOWER and CGMES and a file for power-grid-model alone
write the exact pi circuit. `sp_case188` has both kinds: 600 km of 380 kV
overhead line to `Falkkamp_380` and 80 km of 110 kV cable from there to
`Bornheim_110`, with a reactor for each at Falkkamp.

## 2. Y-bus assembly

### Diagonal entries (π-model + shunts)

The diagonal Y-bus entry of node $i$ is the nodal self-admittance: the sum
of what every branch at the bus stamps on its terminal, plus the explicit
bus shunt:

```math
Y_{ii} = \sum_{k \in \mathcal{N}(i)} \left( y_{s,ik} + y_{0,i}^{(ik)} \right) + y_i^{sh}
```

with $y_{s,ik}$ the series admittance of branch $i-k$, $y_{0,i}^{(ik)}$ its
shunt arm at the terminal $i$ ($y_{sh,ik}/2$ for the symmetric split) and
$y_i^{sh}$ the explicit shunt admittance at bus $i$. The line is the case
$\tau = 1$ of the stamp in section 1; a transformer divides the stamp of its
from terminal by $\lvert \tau \rvert^2$ ($Y_{ff}$ above). The off-diagonal
entry of a line is

```math
Y_{ik} = -y_{s,ik}
```

(a transformer: $-y_{s,ik}/\overline{\tau}$ and $-y_{s,ik}/\tau$, see $Y_{ft}$ and
$Y_{tf}$). For a network of lines the diagonal is therefore the negative
off-diagonal row sum plus the shunt arms and the bus shunt:

```math
Y_{ii} = -\sum_{k \neq i} Y_{ik} + \sum_{k \in \mathcal{N}(i)} y_{0,i}^{(ik)} + y_i^{sh}
```

Only without any shunt (no line charging, no bus shunt) does the row sum
vanish, $Y_{ii} = -\sum_{k \neq i} Y_{ik}$.

The branch builders (`addACLine!`, `addACLinePerKm!`, `addPIModelACLine!`, `addPIModelTrafo!`)
stamp series admittance plus half shunt on each side unless the four
terminal values `g_from_pu`, `b_from_pu`, `g_to_pu`, `b_to_pu` are given
(all four or none); explicit shunts are added as nodal shunt terms when
`bus_shunt_model = "admittance"`.

### [Where the magnetizing admittance sits](@id magnetizing_placement)

The no-load test of a transformer gives one admittance $y_m = G + jB$. The
file formats put it at different places, and each importer keeps the place
of its format.

**Two windings**

![Two-winding transformer: IIDM puts the whole magnetizing admittance behind the tap, UCTE at node 1, CGMES and the imports of MATPOWER and DTF put half on each terminal, the exports write a one-sided part as a bus shunt](assets/magnetizing_two_winding.svg)

- IIDM: all of it in the from arm, the to arm is zero.
- UCTE: all of it at node 1, the winding without regulation. That is the to
  arm, the from arm is zero.
- CGMES: `g` and `b` of both ends are added up and split in half. The SV files
  of the ENTSO-E test configurations are computed this way.
- MATPOWER knows only equal halves, and the DTF import splits the same way.
  The MATPOWER and the CGMES export write the equal part on the branch and the
  rest as a shunt at the bus, named after the branch (see
  [MATPOWER](matpower.md)).

**Three windings**

![Three-winding transformer: IIDM puts the magnetizing admittance of each leg at the bus of the leg, CGMES puts all three at the star point](assets/magnetizing_three_winding.svg)

- IIDM: each leg carries its admittance at its own bus, behind the tap.
- CGMES: each leg carries it at the star point, as in the SV files of the
  ENTSO-E test configurations.

**Does the place change the result?** Only a little. With the short-circuit
voltage $u_k$ and the no-load current $i_0$, both in pu of the rated power
$S_r$, equal halves instead of one side move

- the voltage at the loaded side by about $u_k \, i_0 / 2$,
- the reactive power at each side by $i_0 S_r / 2$ where both sides hold their
  voltage.

| Transformer | $u_k$ | $i_0$ | Voltage | Reactive power |
|---|---|---|---|---|
| 380/110 kV | 12 % | 0.1 % | 0.00006 pu | 0.05 % of $S_r$ |
| 110/20 kV | 12 % | 0.3 % | 0.00018 pu | 0.15 % of $S_r$ |
| 20/0.4 kV | 6 % | 1.5 % | 0.00045 pu | 0.75 % of $S_r$ |

So the place matters when results are compared digit by digit with those of
another program, not for the operation of a network.

### [Bus-shunt modeling modes](@id bus_shunts)

Bus shunts from sources such as the MATPOWER `Gs`/`Bs` columns enter in
one of two ways:

- `"admittance"` (default): the bus shunt admittance $y_i^{sh} = G_i + jB_i$
  is stamped into the Y-bus diagonal as part of $Y_{ii}$.
- `"voltage_dependent_injection"`: the shunt is not stamped into Y-bus; its
  power is evaluated in the nonlinear injection/mismatch path as a local
  voltage-dependent term.

For a bus shunt admittance $y_i^{sh}$ and local voltage magnitude $|V_i|$:

```math
S_i^{sh} = |V_i|^2 \overline{y_i^{sh}}
```

A positive conductance contributes positive active power; the reactive sign
follows the conjugate of the shunt admittance. The rectangular mismatch uses
`S_calc - S_spec`, so the injection mode subtracts $S_i^{sh}$ from the
specified net injection. Both modes give the same solution and never
double-count: each shunt is either stamped into Y-bus or an injection term.

![A bus shunt as a UCTE file writes it, as an admittance and as a constant injection](assets/bus_shunt_models.svg)

**Shunts in UCTE files.** The UCTE format has no shunt element. A reactor or
a capacitor is written as a line with $R = X = 0$, and only its susceptance B
counts: negative for a reactor, positive for a capacitor. Such a line has no
series admittance, $1/(R + jX)$ does not exist. Sparlectra therefore joins the
two nodes with a bus link and puts B as a shunt at node 1. A CGMES file
converted from UCTE has the same lines and is read the same way. Raising X to a
small value instead would keep the B, but adds a branch with a very large
admittance, which makes the equations badly conditioned.

**Constant injection.** Some programs and data exports treat a shunt as a unit
or a negative load with fixed reactive power. That is right at one voltage only.
A real shunt gives $Q = \lvert V \rvert^2 B$, at 0.9 pu 81 % of its rated
power and at 1.1 pu 121 %. Sparlectra keeps every shunt as an admittance. It
cannot tell that a unit or a load in a file is meant as a shunt, so enter it as
a shunt.

A load of 1200 MW and 300 MVAr behind two 380 kV circuits (3 + j30 Ω each), with
a capacitor of 300 MVAr at the load:

| | Admittance | Constant injection |
|---|---|---|
| both circuits | 0.9777 pu, 287 MVAr | 0.9791 pu, 300 MVAr |
| one circuit out | 0.9271 pu, 258 MVAr | 0.9374 pu, 300 MVAr |

In normal operation the difference is small. After an outage the constant
injection looks better than the network is: the capacitor gives less exactly
when the voltage is low. N-1 results and voltage limits are then too optimistic.

**Short circuit.** At the fault the voltage is close to zero, and so is the
reactive power of a shunt. IEC 60909 leaves shunts out of the calculation, the
voltage factor c covers them, and [Short circuit](short_circuit.md) does the
same. A fixed Q has no meaning there, its current $Q/V$ would grow without
limit. If the program takes the injection for a generating unit, it adds a fault
current that does not exist. This happens here too when a file carries the
shunt as a synchronous machine: without $x''_d$ the machine gets the default of
0.2 pu, and 100 MVA then add about 500 MVA of short-circuit power.

## 3. One-sided open branches

A branch carries two terminal flags `from_status`/`to_status` next to the
aggregate `status`. The aggregate stays the user-facing switch
(`setBranchStatus!` sets all three; `status = 1` iff both terminals are
closed); `setBranchTerminalStatus!(br; from =, to =)` opens or closes
single terminals. The terminal state is one of `:closed`, `:open_from`,
`:open_to`, `:open`.

![The four terminal states of a branch: closed, open at the from end, open at the to end, open at both ends](assets/open_branch_states.svg)

### The pi reduction

Take the pi model with series admittance $y_s = 1/(r + jx)$ and the shunt
arms $y_{0,f}$ at the closed and $y_{0,t}$ at the open terminal (both
$(g + jb)/2$ for the symmetric split), terminal `to` open, `from` closed,
no load at the open end. Seen from the closed bus the branch collapses
exactly to the input admittance

![A branch open at the to terminal: both shunt arms are fed from the closed end, the closed bus sees one admittance](assets/open_branch_reduction.svg)

```math
y_{in} = y_{0,f} + \frac{y_s y_{0,t}}{y_s + y_{0,t}}
```

Because $\lvert y_s \rvert \gg \lvert y_{0,t} \rvert$ for any realistic line, $y_{in} \approx
y_{0,f} + y_{0,t} = g + jb$: the one-sided open line draws its **full**
charging, not half of it, and a transformer whose magnetizing arm sits on
the closed side draws exactly that arm.

The implementation uses the equivalent Schur-complement form on the two-port
from `calcAdmittance`, which already carries the complex ratio: with the `to`
end open $y_{in} = Y_{ff} - Y_{ft} Y_{tf} / Y_{tt}$, with the `from` end open
$y_{in} = Y_{tt} - Y_{tf} Y_{ft} / Y_{ff}$. Lines and transformers
(off-nominal ratio, phase shift) are covered uniformly.

### Open-end voltage and power

The voltage at the open terminal follows from the divider (zero current at
the open end): with `to` open $V_{open} = -Y_{tf}/Y_{tt} \cdot V_f$. It
reproduces the Ferranti rise ($|V_{open}| > |V_f|$ for $b > 0$) and is
reported as a branch result (`open_end_vm_pu` / `open_end_va_deg`) without
adding a node to the solved system; the open bus itself is isolated unless
other branches feed it.

![Voltage at both ends of the closed and the open line, and the phasors of the open line](assets/open_branch_voltage.svg)

**Reading the phasor diagram.** It starts at the open end, because nothing but
the charging current $I$ of the far arm flows through the series impedance:
$V_f = V_{open} + (r + jx)\,I$.

1. The voltage $V_{open}$ lies flat. The current $I$ is almost purely
   capacitive and leads it by about 90°.
2. The drop $r\,I$ has the direction of $I$. It only turns $V_f$ a little.
3. The drop $jx\,I$ is another 90° ahead and points against $V_{open}$. This
   makes $V_f$ the shorter of the two.

The dashed arc carries the length of $V_f$ over to $V_{open}$, what is left is
the voltage rise. It grows with $x$ and $b$, about $x b / 2$, and so with the
square of the line length. In the example that is 0.072 pu, the exact value is
0.0775 pu.

The closed terminal carries $S = |V|^2 \cdot \overline{y_{in}}$: the
imaginary part is the charging reactive power, negative because the line
feeds it into the bus. The real part is the power absorbed by $g$ plus the
ohmic loss of the charging current in $r$, small but not zero. The open
terminal carries $S = 0$, and the branch loss equals the active power at the
closed terminal.

The 380 kV line in the picture has $r$ = 0.02, $x$ = 0.16, $g$ = 0.004 and
$b$ = 0.9 pu on 100 MVA. Opened at the to end it feeds 93.5 MVAr into the
closed bus and loses 0.9 MW. That is a little more than $b$ alone (90 MVAr),
because the far arm sits at 1.0775 pu, and twice what the near arm would give
(45 MVAr).

### The equivalent dangling-node formulation

Keeping the full branch and attaching an auxiliary zero-injection PQ bus at
the open end is exactly equivalent for a pure pi branch (the test suite uses
it as the correctness anchor), but it adds one bus per open terminal and
would change bus counts, island reports, result tables and the CGMES
roundtrip identity. Equipment at the open end (a shunt, a load) would need
it and is out of scope.

![What the branch enters into the Y-bus: four entries when closed, a third bus with the auxiliary bus, one diagonal entry in Sparlectra](assets/open_branch_ybus.svg)

What each calculation does with the branch:

- **AC power flow:** the Y-bus gets only $y_{in}$ on the diagonal of the
  closed bus.
- **DC power flow:** the branch is ignored, $B'$ carries no shunts.
- **Short circuit:** the branch is dropped like the charging arms of closed
  branches.

In the results:

- Partial rows are marked `open@to` or `open@from` and counted under
  `Open terminals` in the header.
- `ACPFlowReport.branches` and the detailed CSV carry `terminal_state` and the
  open-end voltage.
- In the bus table an isolated open-end bus shows the Ferranti voltage in its
  V/phi columns, flagged `open-end` in the Control column. This is skipped when
  several one-sided-open branches end at the bus; an energized bus keeps its
  solved voltage.

Example: `exp_open_terminal_line.jl`; the basic workshop tour shows it in
chapter 2.

## 4. Tap-changer modelling layers

Source-format parsing, tap-changer semantics, equivalent-circuit
calculation and the solver representation are separate layers:

```text
Importer (MatpowerIO, DTFImporter, ...)
    | maps source fields -> tap-changer model structs, no physics formulas
    v
transformer.jl        data types only (no behaviour)
    v
equicircuit.jl        pure functions: model + tap position -> (ratio, shift_deg, x_pu?)
    v
Branch.ratio / Branch.shift_deg / Branch.x_pu
    v
Y-bus stamping / rectangular NR / outer-loop control
```

Every tap/PST formula lives once, in `equicircuit.jl`. Importers only
construct model structs and call the helpers.

### Data types (`transformer.jl`)

All tap-changer models share the supertype `AbstractTapChangerModel`.

**Ratio tap changer**: `PowerTransformerTaps` carries the tap range and step
definition (`step`, `lowStep`, `highStep`, `neutralStep`,
`voltageIncrement_kV` / `tapStepPercent`, `tapSign`) plus nameplate metadata
(`neutralU`, `neutralU_ratio`). Its `convention` field makes the ratio
convention explicit; `:neutral_relative` uses the correction
`corr = 1 + (step - neutralStep)·tapStepPercent/100`. The resolver that
drives the branch (`resolve_winding_taps`) multiplies the winding ratio by
`corr`, so $k_{tap} = corr$ in section 1 and a step up raises
$\lvert \tau \rvert$. Side information lives on
`PowerTransformer.tapSideNumber`.

**Phase tap changer**: `PhaseTapChangerModel` classifies the PST technology
via a `kind` field:

```text
kind::Symbol      :symmetrical | :asymmetrical | :tabular
                  (quadrature booster = :asymmetrical with ψ = 90°, no own kind)
step, lowStep, highStep, neutralStep
voltage_step_increment            # per-step voltage increment (linear/nonlinear)
step_phase_shift_increment        # per-step phase increment (linear models)
winding_connection_angle_deg      # ψ, only for :asymmetrical
x_min, x_max                      # X(0), X(αmax) for tap-dependent reactance
table::Union{Nothing,Vector{TapTablePoint}}   # used when kind == :tabular
convention::Symbol
```

**Tap table**: a `PhaseTapChangerModel(kind = :tabular)` is backed by a
non-empty vector of `TapTablePoint` rows (`step`, `ratio`, `angle_deg`,
optional `x_pu`) with strictly ascending, unique steps (validated, never
silently sorted). `lowStep`/`highStep` default to the table range,
`neutralStep` must be a step of the table, and the formula parameters
(`voltage_step_increment`, `winding_connection_angle_deg`, `x_min`, `x_max`)
must be `nothing`. A table overrides the formula path whenever present.
A table on a three-winding leg (`create3WTWindings!` with `phase_taps`)
works the same way; no real delivery with such a table has been checked
yet.

Both kinds attach to a winding: `PowerTransformerWinding` has a
`taps::Union{Nothing,PowerTransformerTaps}` slot and a parallel
`phase_taps::Union{Nothing,PhaseTapChangerModel}` slot, as in CGMES, where a
tap changer hangs on a transformer end.

!!! note "What the winding connection angle ψ means"
    `winding_connection_angle_deg` (ψ) is not a symmetrical-components or
    sequence angle; Sparlectra works in the positive sequence, and ψ lives
    there. ψ is the angle at which a regulator's additional voltage is
    injected relative to the base voltage, the geometry of the regulating
    vector in the complex voltage plane:

    ```math
    \text{regulating vector} = 1 + f \cdot e^{j\psi}, \qquad
    f = (\text{step} - \text{neutralStep}) \cdot u
    ```

    ψ decides how a tap move splits between magnitude and phase: at
    ψ = 0° the added voltage is in phase (a pure longitudinal regulator,
    the regulating vector stays real, `shift_deg` is exactly `0`), at
    ψ = 90° in quadrature (a quadrature booster, mainly a phase shift),
    and for 0° < ψ < 90° ratio and phase change in the proportion set by
    ψ (a combined regulator, Schrägregler).

    From ψ and the tap fraction `f`, `calcPhaseTapAngleRatio` derives the
    effective `ratio` and `shift_deg` stamped into the branch (from-side
    convention: `ratio = 1/|v|`, `shift = -arg(v)`).

### Constructing transformers

Ratio (OLTC) tap changer on a winding:

```julia
taps = PowerTransformerTaps(
  Vn_kV = 110.0,
  step = 0, lowStep = -9, highStep = 9, neutralStep = 0,
  voltageIncrement_kV = 1.1,          # per-step voltage increment
)
# convention defaults to :neutral_relative
```

Symmetrical phase shifter (pure angle regulation):

```julia
pst_sym = PhaseTapChangerModel(
  kind = :symmetrical,
  step = 3, lowStep = -10, highStep = 10, neutralStep = 0,
  voltage_step_increment = 0.012,     # per-step, pu of rated voltage
)
```

Asymmetrical phase shifter / combined regulator (ψ ≠ 0):

```julia
pst_skew = PhaseTapChangerModel(
  kind = :asymmetrical,
  step = 7, lowStep = -13, highStep = 13, neutralStep = 0,
  voltage_step_increment = 0.18 / 13, # e.g. 18 % over 13 steps
  winding_connection_angle_deg = 60.0,
)
# quadrature booster is the same with winding_connection_angle_deg = 90.0
```

Tabular phase shifter (table overrides formulas; carries no formula
parameters):

```julia
table = [
  TapTablePoint(step = -1, ratio = 1.00, angle_deg = -3.0, x_pu = 0.045),
  TapTablePoint(step =  0, ratio = 1.00, angle_deg =  0.0, x_pu = 0.040),
  TapTablePoint(step =  1, ratio = 1.00, angle_deg =  3.0, x_pu = 0.045),
]
pst_tab = PhaseTapChangerModel(
  kind = :tabular,
  neutralStep = 0,                    # must exist in the table
  table = table,                      # lowStep/highStep derived from the table
)
```

Attaching a phase-tap model when building a transformer branch:

```julia
addPIModelTrafo!(
  net = net,
  fromBus = "B1", toBus = "B2",
  r_pu = 0.01, x_pu = 0.08, b_pu = 0.0,
  ratio = 1.0, shift_deg = 0.0, status = 1,
  phase_taps = pst_skew,           # the model drives the branch from here on
)
```

### The resolver

A winding that carries a typed model (`taps`, `phase_taps`) drives its
branch. `resolve_branch_taps!` (`equicircuit.jl`) runs when the transformer
branch is built and whenever a tap controller moves a step: it takes
`ratio` and `shift_deg` of the winding as the neutral point, multiplies the
ratio-tap correction and the phase model's effective ratio onto it, adds
the phase model's shift, derives the branch's tap grid (`tap_min`,
`tap_max`, `tap_step`, `phase_min_deg`, `phase_max_deg`, mean degree per
step) from the model ranges, applies the tap-changer model the
transformer was built with (the `tap_changer_model` keyword of
`addPIModelTrafo!`, kept as `Branch.tap_correction`; DTF passes
`model.tap_changer_model`, SCF the entry of the transformer) to
`r_pu`/`x_pu` from the equipment base, for an asymmetrical phase model
only, and takes the model's own `X(alpha)`
when it carries `x_min`/`x_max` or a table. The branch is then
`taps_derived`.

With a model present the branch always shows the model's values; when the
values the branch was built with differ by more than 1e-9, one line per
transformer in `net.tapModelNotices` says what was replaced and at which
step, and a service run (Web UI, `run_powerflow_api`) writes those lines to
the artifact `tap_models.log`. Without a model the explicit
`ratio`/`shift_deg` and the legacy degree grid stay as they were.
Controllers move the step of a modelled transformer, never `ratio`/`shift`
directly (probe and update pick the step closest to the proposal); the
tap estimation of the state estimator takes the model steps as its states
and fixes them on the model's own steps.

### Behaviour (`equicircuit.jl`)

The equivalent-circuit helpers turn a model plus a tap position into the
branch quantities, one pure function per formula family:

| Function | Purpose |
|---|---|
| `calcRatioTapCorrection(taps; step)` | ratio-tap multiplicative correction `1 + (step - neutralStep)·tapStepPercent/100` |
| `calcRatioTapRange(taps)` | `(tap_min, tap_max, tap_step)` in ratio terms |
| `calcPhaseTapFraction(m; step)` | shared tap fraction `f = (step - neutralStep)·voltage_step_increment` |
| `calcPhaseTapAngleRatio(m; step)` | `(effective_ratio, effective_shift_deg, regulating_vector)` |
| `calcPhaseTapReactance(m, α)` | tap-angle-dependent reactance `X(α)` interpolated between `x_min`/`x_max` |
| `calcPhaseTapTable(m; step)` | exact lookup of a tabular row |

For `calcPhaseTapAngleRatio`, a `:symmetrical` changer computes
`α = 2·atand(f/2)` with magnitude always `1.0`; an `:asymmetrical` changer
maps the regulating vector `1 + f·e^{jψ}` through the low-level primitive
`calcSkewAngleTap`, of which the quadrature booster (ψ = 90°) is a special
case. A `:tabular` model resolves ratio and angle by lookup and reconstructs
the regulating vector from the stored degrees.

### Importer mapping

- DTF builds a `PhaseTapChangerModel(kind = :asymmetrical,
  winding_connection_angle_deg = skew, ...)` and calls
  `calcPhaseTapAngleRatio` for the branch `ratio`/`shift`. The pure
  longitudinal case (ψ = 0) keeps the shift at exactly `0.0`.
- MATPOWER keeps the direct `TAP`/`SHIFT` path, the CGMES "General Case"
  (raw values), without a model struct; shift unit, shift sign and ratio
  convention are import options ([MATPOWER](matpower.md)).
- UCTE builds a `PowerTransformerTaps` from the phase regulation and a
  `PhaseTapChangerModel(kind = :tabular)` from the angle regulation or the
  `##TT` table ([UCTE](ucte_format.md)).

### Tap-impedance correction

`model.tap_changer_model` selects whether a tap step changes the winding
ratio alone (`ideal`, default) or also re-refers the transformer R/X through
the tapped winding (`impedance_correction`, implemented centrally in
`calcTapCorrectedRX` / `calcTapImpedanceCorrectionFactor`); see
[Transformer tap-changer model](configuration.md#Transformer-tap-changer-model).
The switch per path:

| Path | Switch |
|---|---|
| MATPOWER | `model.tap_changer_model`, ratio form, applied once at import; a file with the `mpc.sparlectra.tap_changer_model` marker is not corrected again |
| DTF | `model.tap_changer_model`; applied once at import, or through the typed model when the transformer has a phase model |
| typed models (`addPIModelTrafo!`) | the keyword `tap_changer_model`; it acts on an asymmetrical (or quadrature) phase model only. A ratio model, a symmetrical or a tabular phase model gets no correction factor. |
| SCF | per transformer, the key `tap_changer_model` of its `tap_changer_models` entry, written by the export; `model.tap_changer_model` does not change it |
| CGMES | not applied; the impedance per step comes from the data (tap tables, `xMin`/`xMax`, `TapStepImpedance`) |
| PowSyBl | not applied; the impedance at the import step comes from the r, x, g, b of that tap changer step, and the state estimation takes the step rows as its table |
| UCTE | not applied; with a `##TT` table X follows the step and R is the value at the position of the file, without one R and X of `##T` hold at every position |

In the state estimation,
`state_estimation.tap_estimation.impedance_correction` (`auto`, `off`)
acts on the analytic correction only, decided per transformer. Per-step
data of an imported changer set (CGMES, PowSyBl; tap table rows with r and x, the
reactance curve from `xMin`/`xMax`, `TapStepImpedance` factors) always
follow the step, and the analytic correction is off for that transformer
under both values. A typed model follows the power flow: its `x_min`/`x_max`
curve or x table follows the step under both values, and the correction
factor on R that the power flow applies next to the curve under
`impedance_correction` is taken under `auto` only. A typed x curve or x
table (SCF `tap_changer_models`, `addPIModelTrafo!`, a UCTE `##TT` table)
counts as a step table like the CGMES tables. Without per-step data `auto`
applies the correction of a typed asymmetrical model built with
`impedance_correction` (`Branch.tap_correction`), and `off` keeps the
impedance of the start position (see
[State estimation extensions](state_estimation_extensions.md)).

The factor $|1 + f e^{j\psi}|^2$ is defined for the convention
`reciprocal_from_side` of a typed asymmetrical or quadrature changer. A
typed model in the convention `direct_regulating_vector` under
`impedance_correction` gets the same factor, but no physical chain matches
it (next section). The SCF reader warns once per such transformer.

### One branch or an explicit chain

A transformer with its tap changers is one branch with the complex ratio
$\tau(s)$ at step $s$. An explicit chain (ideal transformer, PI section of the ratio
part, auxiliary bus, PI section of the phase part) has the same terminal
admittance and gives the same power flow for the cases below.

| Changer kind | Series impedance of the chain | Impedance of the one branch |
|---|---|---|
| ratio changer, ratio table | behind the ratio part | constant |
| symmetrical, linear | before or behind the phase part | constant, or the reactance curve |
| asymmetrical and quadrature (CGMES, nameplate), phase table | behind the additional voltage | constant, the reactance curve, or the table r and x |
| asymmetrical and quadrature, typed, reciprocal convention, `impedance_correction` | before the additional voltage | R and X scaled with abs(1 + f e^{j psi})^2 |

No chain matches the typed direct convention under
`impedance_correction`, or a ratio and an asymmetrical changer on one
winding with constant impedance.

### Three-winding transformers

A three-winding transformer is a star (T) equivalent with an auxiliary
star-point bus: each winding becomes its own `PowerTransformerWinding`,
stamped as a separate branch to the AUX bus (`create3WTWindings!`, MVA
method). Every winding carries its own `taps` and `phase_taps` slots; a
phase-shifting winding places the regulating vector on its branch to the
star point, with the same stamping and ψ interpretation as a two-winding
device.

`create3WTWindings!` accepts an optional `phase_tap_side` (winding index
`1..3`, `0` = none) and `phase_taps::PhaseTapChangerModel` pair, the same
1-based convention as `tap_side`; `phase_tap_side` may equal `tap_side` when
a winding carries both a ratio tap and a phase tap:

```julia
psc = PhaseTapChangerModel(kind = :asymmetrical, step = 0, lowStep = -8, highStep = 8, neutralStep = 0, winding_connection_angle_deg = 60.0)
w1, w2, w3 = create3WTWindings!(u_kV = [110.0, 20.0, 10.0], sn_MVA = [100.0, 80.0, 20.0], addEx_Side = [tmp1, tmp2, tmp3], sh_deg = [0.0, 0.0, 0.0], tap_side = 1, tap = tapSettings, phase_tap_side = 2, phase_taps = psc)
```

Not implemented: resolving `w2.phase_taps` into an effective ratio/shift on
the AUX-bus branch, and addressing a single 3WT winding from the outer-loop
`PowerTransformerControl` framework.

## 5. Transformer control (outer loop)

Transformers are regulated within the branch PI model using the complex tap
$\tau = \lvert \tau \rvert e^{j\varphi}$ and without auxiliary nodes: $\lvert \tau \rvert$ for voltage control, $\varphi$
for active-power-flow (PST) control, both together for combined regulation.
Loop mechanics, deadbands, limits and the hook interface:
[Control Framework](control_framework.md). Branch-model specific are the
complex tap in the PI equivalent and the tap-dependent reactance.

### Tap-dependent reactance X(α)

For a PST whose winding carries a typed `PhaseTapChangerModel` with
reactance data, the outer loop couples the series reactance to the tap
angle: every accepted phase-tap move also updates the branch `x_pu`, and the
next outer-loop solve re-stamps the Y-bus from it. Mapping from the
controller's continuous angle to a reactance:

- formula models (`:symmetrical`/`:asymmetrical` with `x_min = X(0)`,
  `x_max = X(αmax)`): `calcPhaseTapReactance` evaluated at the continuous
  angle;
- tabular models: the nearest table row by angle supplies its per-step
  `x_pu` (no interpolation between rows).

The coupling is opt-in per device: a winding without a typed model, a
formula model without `x_min`/`x_max`, or a tabular model without `x_pu`
values keeps its static reactance (MATPOWER general-case PSTs). A CGMES
transformer has no typed model. When its tap table points carry r and x,
or its phase tap changer has an `xMin`/`xMax` curve, the branch stores the
impedance per step (`TapStepImpedance`), and a tap controller that moves
the step sets the impedance of the new step. A CGMES PST without such
data keeps its static reactance. The probe that estimates the tap direction perturbs
the reactance consistently with the apply step, restores both, and refreshes
the branch flows around each probe solve.

### Discrete tap behaviour

```text
tap_ratio_new       = clamp(tap_ratio ± tap_step,             tap_min,       tap_max)
phase_shift_deg_new = clamp(phase_shift_deg ± phase_step_deg, phase_min_deg, phase_max_deg)
```

### Phase-shift control direction (practical probe)

The sign of a phase-shifter control action is probed on the active model,
not hard-coded:

1. Read `P_ab` at the current phase angle.
2. Move the phase tap one step up (`phase_step_deg`, clamped to the
   range; on a modelled transformer one model step), re-solve, read
   `P_ab` again.
3. The sign of `Delta_P_ab` gives the direction in which `P_ab` grows.
4. If `P_ab < target`, move `phi` in that direction; otherwise the
   opposite way.

See [`examples/others/exp_pst_reactance_coupling.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/others/exp_pst_reactance_coupling.jl).

### Controllers

Registration (`addPowerTransformerControl!` with its full keyword set,
master/slave groups via `followers`, declarative YAML entries) and the
controller result surfaces: [Control Framework](control_framework.md).
Branch-model specific is only the inline form, a controller attached while
the transformer branch is created:

```julia
ctrl = PowerTransformerControl(
  trafo = "",
  mode = :voltage,
  target_bus = "B5",
  target_vm_pu = 1.01,
  control_ratio = true,
  control_phase = false,
)

addPIModelTrafo!(
  net = net,
  fromBus = "B1",
  toBus = "B2",
  r_pu = 0.01,
  x_pu = 0.08,
  b_pu = 0.0,
  ratio = 1.0,
  shift_deg = 0.0,
  status = 1,
  controls = [ctrl],
)
```

### Scope and limits

One `target_bus` measurement, one transformer tap as actuator, a
`target_vm_pu ± deadband` objective; parallel transformers on one bus form
a master/slave group ("Master/slave groups for parallel transformers" in
[Control Framework](control_framework.md)). Not covered: auxiliary
transformer nodes, tap variables inside the Newton iteration,
participation-factor allocation and tap-limit redistribution within
transformer groups.

## 6. CGMES / ENTSO-E mapping

The typed tap-changer models follow the CGMES data model:

| Sparlectra | CGMES / CIM |
|---|---|
| `PowerTransformerTaps` | `RatioTapChanger` on a `TransformerEnd` |
| `PowerTransformerTaps.voltageIncrement_kV` / `tapStepPercent` | `RatioTapChanger.stepVoltageIncrement` |
| `PhaseTapChangerModel(kind = :symmetrical)` | `PhaseTapChangerSymmetrical` |
| `PhaseTapChangerModel(kind = :asymmetrical)` | `PhaseTapChangerAsymmetrical` |
| `winding_connection_angle_deg` (ψ) | `PhaseTapChangerAsymmetrical.windingConnectionAngle` |
| quadrature booster (ψ = 90°) | asymmetrical special case (no separate CIM class) |
| `voltage_step_increment` | `PhaseTapChangerNonLinear.voltageStepIncrement` |
| `step_phase_shift_increment` | `PhaseTapChangerLinear.stepPhaseShiftIncrement` |
| `PhaseTapChangerModel(kind = :tabular)` | `PhaseTapChangerTabular` |
| `TapTablePoint` | `PhaseTapChangerTablePoint` / `TapChangerTablePoint` |
| `TapTablePoint.step / ratio / angle_deg / x_pu` | `TapChangerTablePoint.step / ratio / angle / x` |

CGMES recommends exchanging tabular tap data where available instead of
recalculating parameters from technology formulas: a `:tabular` model
overrides the formula path, and the formula kinds (`:symmetrical`,
`:asymmetrical`) are used only without a table. MATPOWER's raw `TAP`/`SHIFT`
corresponds to the CGMES "General Case".

## 7. Related documents

- ENTSO-E, *Phase Shift Transformers Modelling*, CGMES v2.4, 28 May 2014:
  PST technology classification, tap-angle formulas, reactance-versus-angle
  characteristics, tabular exchange.
- IEC 61970-301 (CIM base) and the CGMES profiles: the classes in the
  mapping table above.
- MATPOWER case format documentation: the `TAP` / `SHIFT` branch columns.
- Examples of SparlectraWorkshops.jl ([`examples/others/`](https://github.com/Welthulk/SparlectraWorkshops.jl/tree/main/examples/others)): `tap_control_demo_grid.jl`,
  `tap_control_schraeg_two_controllers.jl`,
  `exp_pst_reactance_coupling.jl`; see the
  [examples overview](examples_overview.md).

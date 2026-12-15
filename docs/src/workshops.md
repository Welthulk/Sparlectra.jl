# Workshops

The workshops and the example programs of Sparlectra live in the repository
[SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl),
with their own documentation:
<https://welthulk.github.io/SparlectraWorkshops.jl/>. Each workshop is a
Literate source with a Jupyter notebook and a documentation page generated
from it; the installer of a workshop folder is described there as well.

| Workshop | Content |
|---|---|
| [Workshop Tour (basic)](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_tour/) | first network, model editing, Q-limits, slack types, OLTC and Q(U) control |
| [Workshop Tour (advanced)](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_tour_advanced/) | remote voltage control, HVDC link, state estimation, FACTS incl. UPFC, N-1, threaded sweeps |
| [Workshop Tour (part 3: coordinated control)](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_tour_control/) | parallel units, master/slave groups, CGMES RegulatingControl |
| [Workshop Tour (foreign formats: CGMES, PowSyBl IIDM)](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_tour_cgmes/) | CGMES import, SV validation and export round trip, PowSyBl IIDM compared with OpenLoadFlow |
| [Slack Types and Short Circuit](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_slack_short_circuit/) | ideal, external grid, distributed slack, IEC 60909-0 currents |
| [Distributed Slack](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_distributed_slack/) | participation weights, normalization, fallback |
| [Transformer Taps](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_transformers/) | OLTC, PST, X(α) characteristic, 3WT star equivalent |
| [State Estimation Basics](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_state_estimation/) | measurement sets, observability, WLS, bad data |
| [State Estimation Diagnostics](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_se_diagnostics/) | normalized residuals, sequential elimination, robust estimation, shunt estimation |
| [Taps, Phasors and Topology](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_se_taps/) | J and its degrees of freedom, tap estimation, PMU phasors, topology errors, islands |
| [TCSC Flow Steering](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_series_compensation/) | FACTS flow control from TCSC to UPFC |
| [Scenarios and Screening](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_scenarios/) | scenarios and N-1 screening |
| [QSTS in Two Modes](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_qsts/) | a day on sp_case14, snapshot run and sequential run with tap and bank controllers |
| [APSLF in Sparlectra](https://welthulk.github.io/SparlectraWorkshops.jl/generated/workshop_apslf/) | analytic power-series solver on a Sparlectra model, convergence radius as a loadability margin, hybrid start |

The example programs: [Examples Overview](examples_overview.md).

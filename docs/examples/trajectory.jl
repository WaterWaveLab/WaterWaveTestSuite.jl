# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveTestSuite
# An energy trajectory that deviates at mid-run and returns at the end.
traj_e = [0.5, 0.5, 0.56, 0.51, 0.5]
r_end = check_conservation(first(traj_e), last(traj_e); known=0.5, atol=1e-12)
r_all = check_conservation(traj_e; known=0.5, atol=1e-12)
println("Endpoints ", r_end.verdict, ", trajectory ", r_all.verdict,
        " at sample ", r_all.data.worst_index)

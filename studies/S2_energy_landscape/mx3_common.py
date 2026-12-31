"""mumax3 script fragments shared by the S2 energy jobs (same material and geometry as the
free relaxations, e.g. run/20261230-204914_blo_D11_R100_Ap10_B400_1a974587/input.mx3)."""

HEADER = """// S2 energy landscape: {what}
// geometry and material identical to the free relaxation ({src})
profile := "{profile}"
thk := 10e-9
c   := 1e-9
SetGridSize(250, 250, 200)
SetCellSize(c, c, c)
EdgeSmooth = 2
SetGeom(ext_ProfileTube(profile, thk))
EnableDemag = true

f   := 0.9 / 7.9
Ms0 := 6e5
mu0Hk := 0.5
Ku0 := Ms0 * (mu0Hk + mu0*f*Ms0) / 2
A0  := (5.3e-3/4) * (5.3e-3/4) / (mu0Hk*Ms0/2)
D0  := 1.1e-3
Msat  = f * Ms0
Aex   = f * A0
Ku1   = f * Ku0
Dbulk = f * D0   // Bloch twin: bulk DMI
alpha = 0.5
Dfull := f * D0

ext_NormalFromProfile(profile)
ext_AnisUAlongNormal = true
etot := 0.0
eex := 0.0
ean := 0.0
ede := 0.0
eze := 0.0
eex0 := 0.0
tq := 0.0
"""

# E_DMI = E_exch(D) - E_exch(D=0): mumax3 adds the DMI field to B_exch.
EVAL = """etot = E_total.Get()
eex = E_exch.Get()
ean = E_anis.Get()
ede = E_demag.Get()
eze = E_Zeeman.Get()
tq = MaxTorque.Get()
Dbulk = 0
eex0 = E_exch.Get()
Dbulk = Dfull
Fprintln("{out}", "{label}", etot, eex, ean, ede, eze, eex0, tq)
"""

LOAD_EVAL = 'm.LoadFile("{path}")\n' + EVAL

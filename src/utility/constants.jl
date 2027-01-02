"""
    c

Speed of light in vacuum [m/s] (`2.99792458e8`), re-exported from `PlasmaPopulations.C_SI`.
"""
const c = C_SI # speed of light, [m/s]

"""
    eV

Electron volt in joules [J] (`1.602176634e-19`), re-exported from `PlasmaPopulations.E_SI`.
"""
const eV = E_SI # electron volt, [J]

"""
    Rₑ

Mean radius of Earth [m] (`6.371e6`).
"""
const Rₑ = 6371.0e3 # Earth radius, [m]

"""
    BMoment_Earth

Earth's dipole magnetic moment vector `SVector(0.0, 0.0, -7.94e22)` [A⋅m²].
"""
const BMoment_Earth = SVector(0.0, 0.0, -7.94e22) # [V*s/(A*m)]

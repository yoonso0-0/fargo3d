#include "fargo3d.h"

void CondInit(void) {
  Fluids[0] = CreateFluid("gas", GAS);
  SelectFluid(0);
  if (WINDSPEED <= 0 || WINDDENSITY <= 0 || WINDMACH <= 0 ||
      AMBIENTSPEED < 0 || AMBIENTDENSITY <= 0 || AMBIENTSOUNDSPEED <= 0 ||
      GAMMA <= 1 || GM < 0 ||
      YMIN <= 0 || YMAX <= YMIN) {
    mastererr("Invalid wind, ambient state, adiabatic index, GM or radial bounds.\n");
    prs_exit(1);
  }
  // The meridional mesh has no azimuthal velocity to absorb frame rotation.
  if (OMEGAFRAME != 0 || Corotating) {
    mastererr("bhlwind needs a nonrotating frame: set OmegaFrame to 0 and Frame to fixed.\n");
    prs_exit(1);
  }
  // Adiabatic sound speed: e = rho c^2/(gamma (gamma-1)).
  real e_amb = AMBIENTDENSITY*AMBIENTSOUNDSPEED*AMBIENTSOUNDSPEED/
    (GAMMA*(GAMMA-1.0));
  OUTPUT(Density);
  OUTPUT(Energy);
  OUTPUT(Tracer);
  OUTPUT(Vy);
  OUTPUT(Vz);
  // Uniform stream along -z. Vy and Vz live on radial and polar faces.
  for (int k = 0; k < Nz+2*NGHZ; ++k)
    for (int j = 0; j < Ny+2*NGHY; ++j) {
      const int i = 0;
      Density->field_cpu[l] = AMBIENTDENSITY;
      Energy->field_cpu[l] = e_amb;
      Tracer->field_cpu[l] = 0.0;
      Vy->field_cpu[l] = -AMBIENTSPEED*cos(Zmed(k));
      Vz->field_cpu[l] = AMBIENTSPEED*sin(Zmin(k));
    }
}

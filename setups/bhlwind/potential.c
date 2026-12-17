//<FLAGS>
//#define __GPU
//#define __NOPROTO
//<\FLAGS>

//<INCLUDES>
#include "fargo3d.h"
//<\INCLUDES>

void compute_potential(real dt) {
  (void)dt;
  FARGO_SAFE(Potential());
}

void Potential_cpu() {
//<USER_DEFINED>
  OUTPUT(Pot);
//<\USER_DEFINED>

//<EXTERNAL>
  real* pot = Pot->field_cpu;
  int pitch = Pitch_cpu;
  int stride = Stride_cpu;
  int size_x = Nx;
  int size_y = Ny+2*NGHY;
  int size_z = Nz+2*NGHZ;
  real gm = GM;
//<\EXTERNAL>

//<INTERNAL>
  int i;
  int j;
  int k;
//<\INTERNAL>

//<CONSTANT>
// real ymin(Ny+2*NGHY+1);
//<\CONSTANT>

//<MAIN_LOOP>
  i = 0;
  for (k = 0; k < size_z; ++k) {
    for (j = 0; j < size_y; ++j) {
#ifdef X
      for (i = 0; i < size_x; ++i) {
#endif
//<#>
      pot[l] = -gm/ymed(j);
//<\#>
#ifdef X
      }
#endif
    }
  }
//<\MAIN_LOOP>
}

//<FLAGS>
//#define __GPU
//#define __NOPROTO
//<\FLAGS>

//<INCLUDES>
#include "fargo3d.h"
//<\INCLUDES>

void NewVelocity_z_cpu () {

//<USER_DEFINED>
  INPUT(Density);
#ifdef Z
  INPUT(Mmz);
  INPUT(Mpz);
  OUTPUT(Vz);
#endif
//<\USER_DEFINED>

//<EXTERNAL>
  real* rho = Density->field_cpu;
#ifdef Z
  real* vz  = Vz -> field_cpu;
  real* mmz = Mmz->field_cpu;
  real* mpz = Mpz->field_cpu;
#endif
#if defined(SPHERICAL) && !defined(X)
  real zmin_mesh = ZMIN;
  real zmax_mesh = ZMAX;
#endif
  int pitch  = Pitch_cpu;
  int stride = Stride_cpu;
  int size_x = Nx+2*NGHX;
  int size_y = Ny+2*NGHY;
  int size_z = Nz+2*NGHZ;
//<\EXTERNAL>

//<INTERNAL>
#if defined(SPHERICAL) && !defined(X)
  real s0, s1, s2, um, uc, w, dz;
#endif
  int i; //Variables reserved
  int j; //for the topology
  int k; //of the kernels
  int ll;
  int llzm;
//<\INTERNAL>

//<CONSTANT>
// real xmin(Nx+1);
// real ymin(Ny+2*NGHY+1);
// real zmin(Nz+2*NGHZ+1);
// real Syk(Nz+2*NGHZ);
// real InvVj(Ny+2*NGHY);
// real Sxi(Nx);
//<\CONSTANT>

//<MAIN_LOOP>

  i = j = k = 0;

#ifdef Z
  for (k=1; k<size_z; k++) {
#endif
#ifdef Y
    for (j=1; j<size_y; j++) {
#endif
#ifdef X
      for (i=XIM; i<size_x; i++) {
#endif
//<#>
#ifdef Z
	ll = l;
	llzm = lzm;
#if defined(SPHERICAL) && !defined(X)
	// Each half momentum carries the face speed but is advected as if it
	// sat at its cell centre. Volume weights cancel those offsets only where
	// the two cells have similar volumes, which fails within a few cells of
	// a pole and leaves an O(1) error in vtheta there. Near a pole on the
	// mesh (ZMIN = 0 or ZMAX = pi), weight the halves so that their effective
	// advection speeds average to the face speed for a regular axisymmetric
	// flow, in which vtheta ~ sin(theta). Elsewhere keep the volume weights.
	w = rho[ll]*Vol(i,j,k)/(rho[ll]*Vol(i,j,k)+rho[llzm]*Vol(i,j,k-1));
	dz = zmin(k)-zmin(k-1);
	if ((fabs(zmin_mesh) < 1e-10 && zmin(k) < 8.5*dz) ||
	    (fabs(zmax_mesh-M_PI) < 1e-10 && M_PI-zmin(k) < 8.5*dz)) {
	  s0 = sin(zmin(k-1));
	  s1 = sin(zmin(k));
	  s2 = sin(zmin(k+1));
	  um = dz*(s0*s0+s1*s1)/(2.0*(cos(zmin(k-1))-cos(zmin(k))));
	  uc = (zmin(k+1)-zmin(k))*(s1*s1+s2*s2)/(2.0*(cos(zmin(k))-cos(zmin(k+1))));
	  w = (s1-um)/(uc-um);
	  w = w*rho[ll]/(w*rho[ll]+(1.0-w)*rho[llzm]);
	}
	vz[ll] = w*mmz[ll]/rho[ll]+(1.0-w)*mpz[llzm]/rho[llzm];
#else
	vz[ll] = (mmz[ll]*Vol(i,j,k)+mpz[llzm]*Vol(i,j,k-1))/(rho[ll]*Vol(i,j,k)+rho[llzm]*Vol(i,j,k-1));
#endif
#ifdef SPHERICAL
	vz[ll] /= ymed(j);
#endif
#endif
//<\#>
#ifdef X
      }
#endif
#ifdef Y
    }
#endif
#ifdef Z
  }
#endif
//<\MAIN_LOOP>
}

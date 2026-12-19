#ifndef SYNTHESIS_ANTENNA_H
#define SYNTHESIS_ANTENNA_H

namespace casacore
{
#include <synthesis/MeasurementComponents/BeamCalc.h>
  
#define MAXGEOM 2000
  /*
   * calcAntenna parameters
   */
  typedef struct
  {
    double sub_h;               /* height of subreflector (on axis) */
    double feed[3];             /* position of the feed */
    double feeddir[3];          /* unit vector pointing along feed */
    double pfeeddir[3];         /* same as above after pathology applied */
    double radius;              /* antenna radius (m) */
    double K;
    double deltar;
    double zedge;               /* height at the edge of the dish */
    double bestparabola;        /* best fit parabola quadratic coef */
    double ftaper;              /* taper of feed */
    double thmax;               /* maximum angle of feed */
    double fa2pi;
    double legwidth;
    double legfoot, legfootz;
    double legapex;
    double legthick;
    double hole_radius;
    double freq, lambda;
    double dir[3];
    double hhat[3], vhat[3];   /* unit vectors orthogonal to dir */
    double z[MAXGEOM];
    double m[MAXGEOM];
    double k[3];
    int ngeom;
    char name[16];
    int gridsize;
  } calcAntenna;
  
  typedef struct
  {
    double subrot[3][3];        /* 3x3 matrix rotating x,y,z or nx,ny,nz */
    double feedrot[3][3];       /* 3x3 matrix rotating x,y,z or nx,ny,nz */
    double subshift[3];         /* 3 length vector */
    double feedshift[3];        /* 3 length vector */
    double subrotpoint[3];      /* 3 vector describing point to rotate sub. */
    double az_offset;           /* azimuth pointing offset (radians) */
    double el_offset;           /* elevation pointing offset (radians) */
    double phase_offset;        /* DC offset in phase (radians) */
    double focus;               /* meters out of focus toward subreflector */
  } Pathology;
  
  typedef struct
  {
    double aper[6];             /* aperture x, y, z, nx, ny, nz */
    double dish[6];             /* dish x, y, z, nx, ny, nz */
    double sub[6];              /* subreflector x, y, z, nx, ny, nz */
    double feed[3];             /* feed x, y, z */
  } Ray;
  
  calcAntenna *newAntenna(double sub_h, double feed_x, double feed_y, double feed_z,
		      double ftaper, double thmax, const char *geomfile);
  void deleteAntenna(calcAntenna *a);
  void Antennasetfreq(calcAntenna *a, double freq);
  void Antennasetdir(calcAntenna *a, const double *dir);
  void alignfeed(calcAntenna *a, const Pathology *p);
  void getfeedbasis(const calcAntenna *a, double B[3][3]);
  void Efield(const calcAntenna *a, 
	      const casacore::Complex *pol, 
	      casacore::Complex *E);
  int Antennasetfeedpattern(calcAntenna *a, const char *filename, double scale);
  calcAntenna *newAntennafromApertureCalcParams(struct ApertureCalcParams *ap);
  void applyPathology(Pathology *P, calcAntenna *a);
  int dishvalue(const calcAntenna *a, double r, double *z, double *m);
  int subfromdish(const calcAntenna *a, double x, double y, double *subpoint);
  int dishfromsub(const calcAntenna *a, double x, double y, double *dishpoint);
  
  Ray *newRay(const double *sub);
  void deleteRay(Ray *ray);
  Pathology *newPathology();
  Pathology *newPathologyfromApertureCalcParams(struct ApertureCalcParams *ap);
  void deletePathology(Pathology *P);
  double dAdOmega(const calcAntenna *a, const Ray *ray1, const Ray *ray2,
		  const Ray *ray3, const Pathology *p);
  double dOmega(const calcAntenna *a, const Ray *ray1, const Ray *ray2,
		const Ray *ray3, const Pathology *p);
  double Raylen(const Ray *ray);
  double feedfunc(const calcAntenna *a, double theta);
  void Pathologize(double *sub, const Pathology *p);
  void intersectdish(const calcAntenna *a, const double *sub, const double *unitdir,
		     double *dish, int niter);
  void intersectaperture(const calcAntenna *a, const double *dish,
			 const double *unitdir, double *aper);
  Ray *trace(const calcAntenna *a, double x, double y, const Pathology *p);
  double feedgain(const calcAntenna *a, const Ray *ray, const Pathology *p);
  
  void tracepol(casacore::Complex *E0, const Ray *ray, casacore::Complex *E1);
  
  int legplanewaveblock(const calcAntenna *a, double x, double y);
  int legplanewaveblock2(const calcAntenna *a, const Ray *ray);
  int legsphericalwaveblock(const calcAntenna *a, const Ray *ray);
};
#endif

#include "icmkit.h"

//****************************************************************************//
// compute the n x n kernel for the ICM estimator of Escanciano 2006
void Kern_Esc(double *z, double *Omg, int *n, int *ncz)
{
  double cp,Dij,Dijsq,Djl,Djlsq,Dil,Dilsq,dd,Aijl;
  int i,j,l,k;
    cp = (double) pow(M_PI,((*ncz/2) - 1))/tgamma((*ncz/2) + 1) ;
  for( i=0; i<*n; i++){
    for ( j=0; j<=i; j++) {
        Aijl=0.0;
      for ( l=0; l<*n; l++) {
          Dijsq=0.0;Djlsq=0.0;Dilsq=0.0; dd=0.0;
          for (k=0; k<*ncz; k++) {
              Dij=0.0;Djl=0.0;Dil=0.0;
              Dij = z[k*(*n)+i]-z[k*(*n)+j]; Dijsq += Dij*Dij;
              Djl = z[k*(*n)+j]-z[k*(*n)+l]; Djlsq += Djl*Djl;
              Dil = z[k*(*n)+i]-z[k*(*n)+l]; Dilsq += Dil*Dil;
              dd += Dil*Djl;
          }//end for (k=0; k<*ncz; k++)
          if ( (Dijsq==0 && Dilsq>0.0) || (Dijsq>0.0 && Dilsq==0.0) || (Dijsq>0.0 && Djlsq==0.0)) {
              Aijl += M_PI;
          }else if(Dijsq==0.0 && Dilsq==0.0){
              Aijl += 2.0*M_PI;
          }else{
              dd = dd/sqrt(Dilsq*Djlsq);
              if (absval(dd)>1.0) { //avoid numerical overflow beyond the [-1,1] bound
                  dd = (double) signum(dd);
              }
              Aijl += absval(M_PI - acos(dd));
          }
      }// end for ( l=0; l<*n; l++)
      Omg[ j*(*n)+i] = cp*Aijl/(*n);
      if (j!=i) {
          Omg[i*(*n)+j]=Omg[j*(*n)+i];//by symmetry
      }//end if(j!=i)
    }// end for ( j=0; j< i; j++)
  }// for( i=1; i< *n;i++)
}// end function
//****************************************************************************//


//****************************************************************************//
// compute the n x n kernel for the ICM estimator of Dominguez & Lobato 2004
void Kern_DL(double *z, double *Omg, int *n, int *ncz)
{
  double tmp,Aijl;
  int i,j,l,k;
  for( i=0; i<*n; i++){
    for ( j=0; j<=i; j++) {
      Aijl=0.0;
      for ( l=0; l<*n; l++) {
        tmp=1.0;// initialise to 1
        for (k=0; k<*ncz; k++) {
          if((z[k*(*n)+l] < z[k*(*n)+i]) || (z[k*(*n)+l] < z[k*(*n)+j])){
            tmp=0.0;
            break;
          }// end if
        }//end for (k=0; k<*ncz; k++)
          Aijl += tmp;
      }// end for ( l=0; l<*n; l++)
      Omg[ j*(*n)+i] = Aijl/(*n);
      if (j!=i) {
        Omg[i*(*n)+j]=Omg[j*(*n)+i];//by symmetry
      }//end if(j!=i)
    }// end for ( j=0; j<= i; j++)
  }// for( i=1; i< *n;i++)
}// end function
//****************************************************************************//


//****************************************************************************//

// diffZ.c — pairwise column-wise differences into an n x n x pz array

// offset helper for 3D array with dims (n, n, pz) in column-major order
// idx(i,j,k) = i + n*j + n*n*k  with 0-based i,j,k
static inline R_xlen_t off3(int i, int j, int k, int n) {
  return (R_xlen_t)i + (R_xlen_t)n*(R_xlen_t)j + (R_xlen_t)n*(R_xlen_t)n*(R_xlen_t)k;
}

// offset helper for matrix Z (n x pz): idx(i,k) = i + n*k
static inline R_xlen_t off2(int i, int k, int n) {
  return (R_xlen_t)i + (R_xlen_t)n*(R_xlen_t)k;
}

// .Call entry: C_diffZ(Z)
// Z: numeric matrix n x pz
SEXP C_diffZ(SEXP Z) {
  if (!isReal(Z) && !isInteger(Z)) {
    Z = PROTECT(coerceVector(Z, REALSXP));
  } else {
    PROTECT(Z);
  }
  
  SEXP dimZ = getAttrib(Z, R_DimSymbol);
  if (dimZ == R_NilValue || LENGTH(dimZ) != 2) {
    UNPROTECT(1);
    error("Z must be a matrix (n x pz).");
  }
  
  int n  = INTEGER(dimZ)[0];
  int pz = INTEGER(dimZ)[1];
  if (n <= 0 || pz <= 0) {
    UNPROTECT(1);
    error("Invalid dimensions: n=%d, pz=%d.", n, pz);
  }
  
  // Allocate output array: n x n x pz
  R_xlen_t len = (R_xlen_t)n * (R_xlen_t)n * (R_xlen_t)pz;
  SEXP out = PROTECT(allocVector(REALSXP, len));
  SEXP dim = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dim)[0] = n;
  INTEGER(dim)[1] = n;
  INTEGER(dim)[2] = pz;
  setAttrib(out, R_DimSymbol, dim);
  
  const double *z = REAL(coerceVector(Z, REALSXP)); // safe if original was integer
  double *a = REAL(out);
  
  // Initialize diagonal slices to 0.0 (newly allocated memory is not guaranteed zeroed)
  for (int k = 0; k < pz; ++k) {
    for (int i = 0; i < n; ++i) {
      a[ off3(i, i, k, n) ] = 0.0;
    }
  }
  
  // Fill strictly lower/upper triangles using antisymmetry
  for (int i = 1; i < n; ++i) {
    for (int j = 0; j < i; ++j) {
      for (int k = 0; k < pz; ++k) {
        double diff = z[ off2(i, k, n) ] - z[ off2(j, k, n) ];
        a[ off3(i, j, k, n) ] = diff;
        a[ off3(j, i, k, n) ] = -diff;
      }
    }
  }
  
  UNPROTECT(3); // Z, out, dim
  return out;
}







//****************************************************************************//


//****************************************************************************//

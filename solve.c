#define TOOSMALL (1.e-17)
#include <stdio.h>

solve(a,n,no)
register double *a;
int n,no;
{
	double cmaxsq,x;
	double cmax,t,coef;
	int i,j,ia,il;
	register int z,z2;

	for(i=0; i<n; i++) {
		cmaxsq=0.0;
		for(j=0; j<n; j++) {
			z=i*no+j;
			x=a[z]*a[z];
			if(x>=cmaxsq) {
				cmaxsq=x;
				cmax=a[z];
			}
		}
		if(cmaxsq==0)return 0;
		cmax=cmax/cmaxsq;
		for(j=0; j<no; j++) {
			z=i*no+j;
			a[z]=a[z]*cmax;
		}
	}

	for(i=0; i<n; i++) {
		il=i;
		z=i*no+i;
		cmaxsq=a[z]*a[z];
		for(ia=i+1; ia<n; ia++) {
			z=ia*no+i;
			x=a[z]*a[z];
			if(x>cmaxsq) {
				il=ia;
				cmaxsq=x;
			}
		}
		if(il!=i)for(j=i; j<no; j++) {
			t=a[z=il*no+j];
			a[z]=a[z2=i*no+j];
			a[z2]=t;
		}
		if(cmaxsq>-TOOSMALL&&cmaxsq<TOOSMALL)return 0;
		cmax=a[z=i*no+i]/cmaxsq;
		a[z]=1.0;
		for(j=i+1; j<no; j++) {
			z=i*no+j;
			a[z]=a[z]*cmax;
		}
		for(ia=0; ia<n; ia++)if(ia!=i) {
			coef=a[z=ia*no+i];
			a[z]=0.0;
			for(j=i+1; j<no; j++) {
				z2=i*no+j;
				t=a[z=ia*no+j];
				x=t*t;
				t=t-coef*a[z2];
				if(t*t<x*1e-24)t=0.0;
				a[z]=t;
			}
		}
	}
	for(i=0; i<n; i++) {
		if(a[z=i*no+i]==0.0)
			for(j=n; j<no; j++)a[i*no+j]=0.0;
	}
	return 1;
}

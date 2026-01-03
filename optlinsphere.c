#include <stdio.h>
#include <math.h>
/* Generate Ls.M.N Linear Sphere designs for M dimensions
   and N runs.  R H Hardin and N J A Sloane, Aug 22, 1992

	These were all designed as j-optimal, but have
	type a,b,d,e,i,j optimality except for

		M=1 N=3,5,7 is not a-,d-, or i-optimal (change 0 to 1 and it is)
		M=3 N=5 is not a-optimal

	10 sphere a b c
	20 model 1+a+b+c

	$ cc optlinsphere.c -lm -o optlinsphere
	$ optlinsphere Ls.23.32.tag

   will create Ls.23.32.tag and put the 23d 32-point design into it.
   The "Ls" and "tag" are arbitrary strings.
*/

main(ac,av)
char *av[];
{
	FILE *f;
	char *p,*q;
	int i,j,k,m,mm,n;
	double x1,x2,x3;
	double sr,z,cen,cz,c,con;
	double tpi=atan(1.)*8;
	double pw=tpi/24;
	char *fmt="%.8f\n";
	if(ac<2) {
error:
		fprintf(stderr,"%s filename, where filename is string.M.N.string M=dim N=runs\n",
			av[0]);
		exit(1);
	}
	for(p=q=av[1]; *p; p++)if(*p=='/')q=p+1;
	for(p=q; *p&&*p!='.'; p++);
	if(!*p)goto error;
	m=atoi(++p);
	while(*p&&*p!='.')p++;
	if(!*p)goto error;
	n=atoi(++p);
	if(m*n<=0)goto error;
	f=fopen(av[1],"w");
	if(f==0)goto error;
	c=sqrt(1./m);
	con=sqrt(2./m);
	if(m==1) {
		for(i=0; i<n; i++) {
			if(n%2&&i==n-1&&n<9)c=0;
			fprintf(f,fmt,c);
			c*= -1;
		}
	}
	else if(m%2&&n==m+2) {
		for(mm=(m-1)/2; mm<=(m-1)/2+1; mm++) {
			sr=sqrt(1.+mm);
			z=(sr-1)/mm;
			cen=sr/(1+mm);
			cz=sr/sqrt((double)mm);
			if(mm!=(m-1)/2)for(j=mm; j<m; j++)fprintf(f,fmt,0.);
			for(j=0; j<mm; j++)fprintf(f,fmt,-cen*cz);
			if(mm==(m-1)/2)for(j=mm; j<m; j++)fprintf(f,fmt,0.);
			for(i=0; i<mm; i++) {
				if(mm!=(m-1)/2)for(j=mm; j<m; j++)
					fprintf(f,fmt,0.);
				for(j=0; j<mm; j++)
					if(i==j)fprintf(f,fmt,((1+z)-cen)*cz);
					else fprintf(f,fmt,(z-cen)*cz);
				if(mm==(m-1)/2)for(j=mm; j<m; j++)
					fprintf(f,fmt,0.);
			}
		}
	}
	else if(m%2&&n%2) {
		for(i=0; i<n; i++) {
			for(j=3; j<m; j+=2) {
				x1=tpi*((j-1)/2+3)*i/(double)n;
				fprintf(f,fmt,con*cos(x1));
				fprintf(f,fmt,con*sin(x1));
			}
			x1=tpi*i/(double)n;
			x2=2*x1;
			x3=3*x1;
			fprintf(f,fmt,con*(sin(pw)*sin(x1)+cos(pw)*sin(x3)));
			fprintf(f,fmt,con*(-sin(pw)*cos(x1)+cos(pw)*cos(x3)));
			fprintf(f,fmt,con*cos(x2));
		}
	}
	else {
		for(i=0; i<n; i++) {
			for(j=1; j<m; j+=2) {
				x1=tpi*((j-1)/2+1)*i/(double)n;
				fprintf(f,fmt,con*cos(x1));
				fprintf(f,fmt,con*sin(x1));
			}
			if(j==m)fprintf(f,fmt,c);
			c*= -1;
		}
	}
	fclose(f);
	exit(0);
}

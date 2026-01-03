/* simple program to overwrite the moments.h moments matrix
   by the identity matrix.
   (valid moments for 2-level discrete in each coordinate)
   cc ident.c -o ident
   ident
   overwrites moments.h in the current directory
*/
#include <stdio.h>
main()
{
	char in[16384];
	FILE *mom,*new;
	int i,j,k;
	mom=fopen("moments.h","r");
	if(mom==0) {
		fprintf(stderr,"can't read moments.h\n");
		exit(1);
	}
	new=fopen("new.h","w");
	if(new==0) {
		fprintf(stderr,"can't write new moments.h\n");
		exit(1);
	}
	i=k=0;
	while(fgets(in,sizeof in,mom)) {
		if(strncmp(in,"#define MOM ",12)==0)k=atoi(in+12);
		if(*in=='{') {
			if(i==0)for(i=0; i<k; i++) {
				fprintf(new,"{");
				for(j=0; j<k; j++) {
					if(i==j)fprintf(new,"1");
					else fprintf(new,"0");
					if(j<k-1)fprintf(new,",");
				}
				fprintf(new,"}");
				if(i<k-1)fprintf(new,",");
				fprintf(new,"\n");
			}
		}
		else fprintf(new,"%s",in);
	}
	fclose(mom);
	fclose(new);
	unlink("moments.h");
	link("new.h","moments.h");
	unlink("new.h");
	exit(0);
}

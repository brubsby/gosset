#include <stdio.h>
#include <ctype.h>
main(ac,av)
char *av[];
{
	char in[8192];
	char jn[8192];
	int i,j,k;
	FILE *f,*g;
	for(k=1; k<ac; k++) {
		f=fopen(av[k],"r");
		if(f==0) {
			fprintf(stderr,"can't read %s\n",av[k]);
			exit(1);
		}
		sprintf(in,"M%s",av[k]);
		if(g=fopen(in,"r")) {
			fprintf(stderr,"%s exists, no write!\n",in);
			exit(1);
		}
		g=fopen(in,"w");
		if(g==0) {
			fprintf(stderr,"can't create %s\n",in);
			exit(1);
		}
		printf("\n/* %s */\n",av[k]);
		fprintf(g,"#include \"./Mheader.h\"\n");
		while(fgets(in,sizeof in,f)) {
			if(strncmp(in,"#include ",9)==0)continue;
			if(strncmp(in,"typedef ",8)==0)continue;
			for(i=j=0; in[i]; ) {
				if(strncmp(in+i,"return;",7)==0) {
					strcpy(jn+j,"return Void;");
					j+=12;
					i+=7;
					continue;
				}
				jn[j++]=in[i++];
			}
			jn[j]=0;
			strcpy(in,jn);
			if(str(in,f,g))continue;
			if(strncmp(in,"#define ",8)==0) {
				if(strncmp(in+8,"GOSSETSRC",9)==0)continue;
				if(strncmp(in+8,"CODELIB",7)==0)continue;
				for(;;) {
					printf("%s",in);
					i=strlen(in);
					if(i<2||in[i-2]!='\\')break;
					if(fgets(in,sizeof in,f)==0)break;
				}
			}
			else fprintf(g,"%s",in);
		}
		fclose(f); fclose(g);
	}
}
str(in,f,g)
char *in;
FILE *f,*g;
{
	int k;
	char save[8192];
	if(strncmp(in,"struct ",7)!=0)return 0;
	k=strlen(in);
	if(in[k-2]!='{')return 0;
	fprintf(stdout,"extern ");
	fprintf(stdout,"%s",in);
	strcpy(save,in); save[k-2]=0;
	do {
		if(fgets(in,8192,f)==0)return 1;
		fprintf(stdout,"%s",in);
		if(*in=='}'&&in[1]!=';')fprintf(g,"%s %s",save,in+1);
	} while(*in!='}');
	return 1;
}

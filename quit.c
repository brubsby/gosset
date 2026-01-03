#include <stdio.h>
int quittime;
int quitflag;
char *quit()
{
	static char filename[100];
	FILE *f;
	int t;
	static int tlast;
	static char in[100];
	if(*filename==0) {
		sprintf(filename,"%d.quit",getpid());
	}
	t=time(0);
	if(quittime&&t>quittime)return "";
	if(t<tlast+5)return 0;
	tlast=t;
again:
	if(f=fopen(filename,"r")) {
		if(fgets(in,sizeof in,f)==0)*in=0;
		if(*in&&in[strlen(in)-1]=='\n')in[strlen(in)-1]=0;
		fclose(f);
		if(strncmp(in,"sleep",5)==0) {
			if(quittime)t=time(0);
			sleep(1+atoi(in+5));
			if(quittime)quittime+=time(0)-t;
			goto again;
		}
		unlink(filename);
		if(*in==0)quitflag++;
		return in;
	}
	return 0;
}

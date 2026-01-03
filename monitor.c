#define MONDEBUG 0
#define SIGNAL1 SIGINT
#define SIGNAL2 SIGINT
#define MOMTIME 600
int momtime=MOMTIME;
#define MOMITER 4000
int momiter=MOMITER;
#define MOMSYMMETRY 1000
int momsymmetry=MOMSYMMETRY;
char *momheader;
#define TINY 1e-8
double tiny=TINY;
#define DESTIME 100000
int destime=DESTIME;
#define DESEXTRA 0
#define DESSTEPS 10000
int desruns=0;
int dessteps=DESSTEPS;
char *dstart=0;
#define DESPROC 1
int desproc=DESPROC;
#define DESN 1
int desn=DESN;
char *vvvcmd=""; /* comparison in design. option to vvv */
char *filehead="v"; /* v = iv, d = d */
char *IVtag="IV"; /* tag IV= for design remarks */
#define NPROC 50
int design[NPROC];
int nproc;
char *inprog;
int designend,designtodo,designstart;
#include <signal.h>
#include <sys/types.h>
#include <sys/stat.h>
#define LOOPDELAY 6
double delay;
#define NJOB (NPROC*2+1)
char infile[20];
int pid;
int infd;
int offset;
struct stat statbuf;
struct job {
	char *com;
	int id;
	int time;
	int (*funct)();
} job[NJOB];


start(s,f0,f1,f2,funct)
int (*funct)();
char *f0,*f1,*f2;
char *s;
{
	int i,j,k;
	if(MONDEBUG)printcmd(s);
	fflush(stderr);
	fflush(STDOUT);
	for(;;) {
		for(k=0; k<NJOB; k++)if(job[k].id==0)break;
		if(k<NJOB)break;
		oidle();
		terminate();
	}
	i=fork();
	if(i==0) {
		if(f0) {
			close(0); open(f0,0);
		}
		if(f1) {
			close(1); unlink(f1); creat(f1,0666);
		}
		if(f2) {
			close(2); unlink(f2); creat(f2,0666);
		}
		breakout(s);
		execvp(f[0],f);
		_exit(1);
	}
	job[k].id=i;
	job[k].com=STRDUP(s);
	job[k].time=time(0);
	job[k].funct=funct;
	return i;
}

/* calls diverted to oidle(); this function moved into fakewait */
idle()
{
	fflush(STDOUT);
	fflush(stderr);
	if(delay==0)delay=2;
	else delay*=1.02;
	if(delay>LOOPDELAY)delay=LOOPDELAY;
	sleep((int)delay);
}

terminate()
{
	int k;
	fakewait();
	for(k=0; k<NJOB; k++) {
		if(job[k].id==0)continue;
		if(kill(job[k].id,0)!=0) {
			delay=0;
			jobdied(k);
			job[k].id=0;
			if(job[k].com)free(job[k].com);
			job[k].com=0;
		}
	}
}

killall()
{
	int k;
	for(k=0; k<NJOB; k++)if(job[k].id)kill(job[k].id,SIGNAL1);
}

char *myfgets(s,n,f)
char *s;
FILE *f;
{
	int i,j,k;
	if(mainac>1) {
		strncpy(s,mainav[1],n);
		mainav++;
		mainac--;
		return "";
	}
	if(pid==0) {
		fflush(STDOUT);
		fflush(stderr);
		pid=getpid();
		sprintf(infile,"%d.input",pid);
		unlink(infile);
		infd=creat(infile,0666);
		if(infd<0) {
			fprintf(STDOUT,"can't create %s\n",infile);
			EXIT(1);
		}
		if((i=fork())==0) {
			while(fgets(s,n,f)) {
				for(i=0; i<n&&s[i]!='\n'; i++);
				if(i<n&&s[i]=='\n')i++;
				write(infd,s,i);
			}
			_exit(0);
		}
		fclose(f);
		fopen("/dev/null","r");
		for(k=0; k<NJOB; k++) {
			if(job[k].id==0) {
				job[k].id=i;
				job[k].com=STRDUP("input daemon");
				job[k].funct=0;
				job[k].time=time(0);
				break;
			}
		}
		close(infd);
	}
loop:
	fflush(STDOUT);
	fflush(stderr);
	i=stat(infile,&statbuf);
	if(i!=0) {
		fprintf(STDOUT,"can't stat %s\n",infile);
		EXIT(1);
	}
	if(statbuf.st_size>offset) {
		infd=open(infile,0);
		lseek(infd,offset,0);
		i=read(infd,s,n);
		close(infd);
		if(i<=0) {
			fprintf(STDOUT,"bad read %d bytes\n",i);
			EXIT(1);
		}
		for(j=0; j<i; j++)if(s[j]=='\n')break;
		if(j<n-1)s[j+1]=0;
		offset+=j+1;
		delay=0;
		return "";
	}
	if(daemoneof())return 0;
	terminate();
	oidle();
	dogreps();
	goto loop;
}

dogreps() {
	if(greptime&&time(0)>greptime)jobstat();
}

daemoneof()
{
	int i;
	for(i=0; i<NJOB; i++)if(job[i].id&&STRCMP(job[i].com,"input daemon")==0)return 0;
	return 1;
}

double getvvv(hd,filename,m,n,vvvcmd)
char *hd,*filename;
char *vvvcmd;
{
	FILE *popen();
	FILE *p;
	char in[1024];
	int i,j,k;
	char *q;
	char *vvvtype;
	char tmpfile[100];
	vvvtype="i"; if(*vvvcmd=='-')vvvtype=vvvcmd+1;
	sprintf(in,"%s/%s",hd,filename);
	p=fopen(in,"r");
	if(p==0)return -.5;
	for(i=0; fgets(in,sizeof in,p); i++);
	fclose(p);
	if(i!=m*n)return -.5;
	sprintf(tmpfile,"%s/tmp%d",hd,pid);
	sprintf(in,"%s/vtrace -tiny 1e-20 -program check -type %s %s/%s 2>%s/vtrace.check > %s; %s/vvv %s %s",
			hd,vvvtype,hd,filename,hd,tmpfile,hd,vvvcmd,tmpfile);
	p=popen(in,"r");
	if(p==0) {
		unlink(tmpfile);
		return -.5;
	}
	if(fgets(in,sizeof in,p)) {
		pclose(p);
		unlink(tmpfile);
		for(q=in; *q==' '; q++);
		while(*q&&*q!=' ')q++;
		while(*q==' ')q++;
		return atof(q);
	}
	pclose(p);
	unlink(tmpfile);
	return -.5;
}

cc(s)
char *s;
{
	char cmd[1024];
	char src[1024],obj[1024];
	int i,j,k;
	breakout(s);
	for(k=0; f[k]; k++) {
		sprintf(src,"%s.c",f[k]);
		sprintf(obj,"%s.o",f[k]);
		sprintf(cmd,"cd %s; %s -I. %s/%s",header,CC,*GOSSETSRC?GOSSETSRC:"..",src);
		i=SYSTEM(cmd);
		if(i)return 0;
	}
	return 1;
}


load(s,target)
char *s;
char *target;
{
	char cmd[1024];
	char src[1024],obj[1024];
	int i,j,k;
	breakout(s);
	sprintf(cmd,"%s",compiler);
	for(k=0; f[k]; k++) {
		if(*GOSSETSRC)sprintf(src,"%s/%s.c",GOSSETSRC,f[k]);
		else sprintf(src,"%s.c",f[k]);
		sprintf(obj,"%s/%s.o",header,f[k]);
		if(!newer(obj,src)) {
			fprintf(STDOUT,"%s is not marked newer than %s\n",
				obj,src);
			return 0;
		}
		strcat(cmd," ");
		strcat(cmd,obj);
	}
	strcat(cmd," -lm -o ");
	strcat(cmd,target);
	i=SYSTEM(cmd);
	if(i)return 0;
	if(stat(target,&statbuf))return 0;
	if(statbuf.st_mode&0100)return 1;
	return 0;
}

newcc(s)
char *s;
{
	char cmd[1024];
	char src[1024],obj[1024];
	int i,j,k;
	breakout(s);
	for(k=0; f[k]; k++) {
		sprintf(src,"%s.c",f[k]);
		sprintf(obj,"%s/%s.o",header,f[k]);
		if(newer(obj,src))continue;
		sprintf(cmd,"cd %s; %s -I. %s/%s",header,CC,*GOSSETSRC?GOSSETSRC:"..",src);
		i=SYSTEM(cmd);
		if(i)return 0;
	}
	return 1;
}

newccf(h,s,f1,f2)
char *h,*s,*f1,*f2;
{
	char cmd[1024];
	char src[1024],obj[1024];
	int i,j,k;
	breakout(s);
	for(k=0; f[k]; k++) {
		sprintf(src,"%s.c",f[k]);
		sprintf(obj,"%s/%s.o",h,f[k]);
		if(newer(obj,src)&&(f1==0||newer(obj,f1))
			&&(f2==0||newer(obj,f2)))continue;
		sprintf(cmd,"cd %s; %s -I. %s/%s",h,CC,*GOSSETSRC?GOSSETSRC:"..",src);
		i=SYSTEM(cmd);
		if(i)return 0;
	}
	return 1;
}

momprint(jj)
int jj;
{
	int i,j,k;
	FILE *ff;
	char fn[100];
	char *p;
	char in[1024];
	p=job[jj].com;
	for(i=0; p[i]&&p[i]!='/'; i++)fn[i]=p[i];
	strcpy(fn+i,"/moments.prog");
	k=0;
	if(ff=fopen(fn,"r")) {
		if(fgets(in,sizeof in,ff))k=atoi(in);
		fclose(ff);
	}
	for(i=0; p[i]&&strncmp(p+i,"-time ",6); i++);
	if(p[i])j=atoi(p+i+6); else j=0;
	for(i=0; p[i]&&strncmp(p+i,"-iterate ",9); i++);
	if(p[i])i=atoi(p+i+9); else i=0;
	sprintf(END(outlines)," moments %d samples. n=%d time=%d",k,i,j);
}

runmoments(s)
char *s;
{
	char cmd[1024];
	char f1[1024],f2[1024];
	fprintf(STDOUT,"\nstart moments:\n");
	fprintf(STDOUT,"moments time=%d n=%d sym=%d &\n",momtime,momiter,momsymmetry);
	sprintf(f1,"%s/moments.prog",header); unlink(f1);
	fflush(STDOUT);
	sprintf(cmd,"%s/moments -writefile %s/moments.h -time %d -iterate %d -progfile %s/moments.prog -sym %d",header,header,momtime,momiter,header,momsymmetry);
	sprintf(f1,"%s/moments.1",header);
	sprintf(f2,"%s/moments.2",header);
	inprog="moments";
	if(momheader)free(momheader);
	momheader=STRDUP(header);
	return start(cmd,0,f1,f2,momprint);
}

makemoments(s)
char *s;
{
	char target[100];
	char essefile[100];
	char momfile[100];
	char omomfile[100];
	char CCsave[100];
	int samples;
	sprintf(essefile,"%s/esse.program",header);
	sprintf(momfile,"%s/moments.h",header);
	strcpy(CCsave,CC);
	if(newer(momfile,essefile)&&(samples=getsamples(header))>0) {
		sprintf(CC,"%s -c%s -DAVERAGE",compiler,cflags);
		if(debug)fprintf(STDOUT,"program is unchanged with respect to moments\n");
		fprintf(STDOUT,"averaging new with %d old samples in %s\n",samples,momfile);
		sprintf(omomfile,"%s/oldmoments.h",header);
		unlink(omomfile);
		link(momfile,omomfile);
		unlink(momfile);
	}
	if(cc("moments")==0||newcc("quit")==0) {
		fprintf(STDOUT,"something wrong running moments\n");
		strcpy(CC,CCsave);
		return 0;
	}
	strcpy(CC,CCsave);
	sprintf(target,"%s/%s",header,"moments");
	if(load("moments quit",target)==0) {
		fprintf(STDOUT,"something wrong loading %s\n",target);
		return 0;
	}
	return 1;
}

SYSTEM(s)
char *s;
{
	char cmd[2048];
	FILE *p;
	int i,i1,i2;
	if(*s=='-')s++; else printcmd(s);
	strcpy(cmd,s);
	for(i=i1=i2=0; cmd[i]; i++) {
		if(cmd[i]=='>') {
			if(i&&cmd[i-1]=='2')i2++;
			else i1++;
		}
	}
	if(i1) {
		return system(s);
	}
	if(i2==0)strcat(cmd," 2>&1");
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute!\n");
		return -1;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		fprintf(STDOUT,"%s",cmd);
		fflush(STDOUT);
	}
	fflush(STDOUT);
	return pclose(p);
}

printcmd(s)
char *s;
{
	int i;
	putc('\t',STDOUT);
	for(i=0; s[i]; i++) {
		putc(s[i],STDOUT);
		if(i%65==64)fprintf(STDOUT,"\n\t    ");
	}
	putc('\n',STDOUT);
	fflush(STDOUT);
}

okcompile()
{
	int i;
	if(header==0) {
		fprintf(STDOUT,"need directory tag\n");
		fprintf(STDOUT,"\tdirectory NAME/* will contain\n");
		fprintf(STDOUT,"\tcompiled *.h files\n");
		fprintf(STDOUT,"\tuse  e.g.  'cd mycube'\n");
		return 0;
	}
	for(i=0; i<NLINES; i++)if(lines[i])return 1;
	fprintf(STDOUT,"no program: use old or enter one\n");
	return 0;
}

int igprog;
okmoments()
{
	char essefile[100];
	FILE *f;
	char in[1024];
	int i;
	static char *hfiles[] = {
		"constraint.h",
		"define.h",
		"interp.h",
		"moments.h",
		"random.h",
		"regrad.h",
		"renorm.h",
		"uconstraint.h",
		"udefine.h",
		"urandom.h",
		"uregrad.h",
		"urenorm.h",
		"samplecv.h",
		0
	};
	if(okcompile()==0)return 0;
	for(i=0; hfiles[i]; i++) {
		sprintf(in,"%s/%s",*GOSSETSRC?GOSSETSRC:".",hfiles[i]);
		if(stat(in,&statbuf))continue;
		fprintf(STDOUT,"a file '%s' exists in the source directory.\n",hfiles[i]);
		fprintf(STDOUT,"it must be moved or deleted, or the c compiler\n");
		fprintf(STDOUT,"will accidently use it instead of the right one.\n");
		return 0;
	}
	if(igprog==0&&moments<0) {
		fakewait();
		if(kill(-moments,0))moments=0,inprog=0;
	}
	if(igprog==0&&moments<0) {
		fprintf(STDOUT,"moments is running\n");
		return 0;
	}
	sprintf(essefile,"%s/esse.program",header);
	if(f=fopen(essefile,"r")) {
		if(cmpesse(f)==0) {
			fclose(f);
			sprintf(essefile,"%s/define.h",header);
			if(stat(essefile,&statbuf)==0)return 1;
		}
		else fclose(f);
	}
	fprintf(STDOUT,"need to compile the new program\n");
	fprintf(STDOUT,"type 'compile' to write out new *.h files\n");
	return 0;
}

clearsymtab()
{
	int k;
	for(k=0; k<nsymtab; k++)clearst(symtab+k);
	nsymtab=0;
}

makequit(i)
{
	FILE *f;
	char fn[100];
	sprintf(fn,"%d.quit",i);
	fprintf(STDOUT,"preparing %s to flag a quit\n",fn);
	f=fopen(fn,"w");
	if(f==0) {
		fprintf(STDOUT,"can't write %s\n",fn);
		return;
	}
	fclose(f);
}

char *examdesign(s,fn)
char *s,*fn;
{
	char qf[100],ef[100];
	static char wfile[100];
	FILE *f;
	int i,j,k;
	if(strncmp(s,"design.",7)==0) {
		k=atoi(s+7);
	}
	else {
		for(k=0; k<nproc; k++)if(design[k]<0)break;
	}
	fakewait();
	if(k>=nproc||k<0||(design[k]<0&&kill(-design[k],0)))return 0;
	for(i=0; i<NJOB; i++)if(job[i].id== -design[k])break;
	if(i>=NJOB)return 0;
	sprintf(ef,"%d.quit.x",job[i].id);
	sprintf(qf,"%d.quit",job[i].id);
	if(*fn=='/')sprintf(wfile,"%s",fn);
	else sprintf(wfile,"%s/%s",header,fn);
	fprintf(STDOUT,"\nrm -f %s\n",wfile);
	unlink(wfile);
	if(f=fopen(ef,"w")) {
		fprintf(f,"%s\n",wfile);
		fclose(f);
		link(ef,qf);
		unlink(ef);
		fprintf(STDOUT,"%s requests a dump into %s\n",qf,wfile);
		fprintf(STDOUT,"\tiv %s for its IV\n\tinterp %s for a print\n",
			fn,fn);
		return wfile;
	}
	return 0;
}

newer(f1,f2)
char *f1,*f2;
{
	int i,j,k;
	if(stat(f1,&statbuf))return 0;
	i=statbuf.st_mtime;
	if(stat(f2,&statbuf))return 0;
	if(statbuf.st_mtime<i)return 1;
	return 0;
}

jobstat()
{
	int i,j,k;
	fakewait();
	sprintf(outlines,"%5s %6s\n","  pid"," etime");
	for(i=0; i<NJOB; i++) {
		if(job[i].id==0)continue;
		if(kill(job[i].id,0))continue;
		sprintf(END(outlines),"%5d %6d",job[i].id,time(0)-job[i].time);
		if(job[i].funct)(*job[i].funct)(i);
		else if(job[i].com)sprintf(END(outlines)," %s",job[i].com);
		sprintf(END(outlines),"\n");
	}
	sprintf(END(outlines),"\n");
	if(greptime) {
		outgrep(outlines);
		greptime=time(0)+grepdelta;
	}
	else fprintf(STDOUT,"%s",outlines);
	terminate();
}

int order;

fakewait()
{
	int i,j;
	fflush(STDOUT);
	fflush(stderr);
	if(delay==0)delay=1;
	else delay*=1.02;
	if(delay>LOOPDELAY)delay=LOOPDELAY;
	if((i=fork())==0) {
		sleep((int)delay);
		_exit(0);
	}
	else if(i>0) {
		while((j=wait(0))>0&&j!=i);
	}
}

makevvv(s)
char *s;
{
	char target[100],essefile[100],moments[100];
	sprintf(essefile,"%s/esse.program",header);
	sprintf(target,"%s/vvv",header);
	sprintf(moments,"%s/moments.h",header);
	if(newer(target,essefile)&&newer(target,moments)) {
		if(debug)fprintf(STDOUT,"program is unchanged with respect to vvv\n");
		return 1;
	}
	if(cc("bpvvv")==0||newcc("bpvvvmain solve")==0
		||load("bpvvv bpvvvmain solve",target)==0) {
		fprintf(STDOUT,"something wrong in vvv\n");
		return 0;
	}
	return 1;
}

makeinterp(s)
char *s;
{
	char target[100],essefile[100];
	sprintf(essefile,"%s/esse.program",header);
	sprintf(target,"%s/interp",header);
	if(newer(target,essefile)) {
		if(debug)fprintf(STDOUT,"program is unchanged with respect to interp\n");
		return 1;
	}
	if(newccf(header,"interp",essefile,0)==0||load("interp",target)==0) {
		fprintf(STDOUT,"something wrong in interp\n");
		return 0;
	}
	return 1;
}

makevtrace(s)
char *s;
{
	char target[100],essefile3[100],moments[100],essefile2[100];
	char essefile[100];
	sprintf(essefile3,"%s/esse.program3",header);
	sprintf(essefile2,"%s/esse.program2",header);
	sprintf(essefile,"%s/esse.program",header);
	sprintf(target,"%s/vtrace",header);
	sprintf(moments,"%s/moments.h",header);
	if(newer(target,essefile3)&&newer(target,moments)) {
		if(debug)fprintf(STDOUT,"program is unchanged with respect to vtrace\n");
		return 1;
	}
	if(
		newccf(header,"bpvvv",essefile,moments)==0||
		newccf(header,"bpwilde",essefile2,0)==0||
		newccf(header,"bpuvvv",essefile,moments)==0||
		newccf(header,"bpuwilde",essefile2,0)==0||
		newccf(header,"gv",essefile3,0)==0||
		newcc("quit solve")==0||
		load("bpwilde gv quit bpvvv bpuvvv bpuwilde solve",target)==0) {
		fprintf(STDOUT,"something wrong in vtrace\n");
		return 0;
	}
	return 1;
}

okdesign()
{
	int i,j,k;
	char essefile[100],momfile[100];
	FILE *f;
	if(okcompile()==0)return 0;
	if(okmoments()==0)return 0;
	if(igprog==0)for(i=0; i<nproc; i++) {
		if(design[i]<0) {
			j=design[i];
			terminate();
			if(kill(-design[i],0)&&design[i]==j)design[i]=0;
		}
		if(design[i]<0) {
			fprintf(STDOUT,"design is already running.\n");
			return 0;
		}
	}
	sprintf(essefile,"%s/esse.program",header);
	sprintf(momfile,"%s/moments.h",header);
	if(!newer(momfile,essefile)) {
		fprintf(STDOUT,"need to run moments before design\n");
		return 0;
	}
	sprintf(essefile,"%s/esse.program3",header);
	if(f=fopen(essefile,"r")) {
		if(cmpesse3(f)==0) {
			fclose(f);
			return 1;
		}
		fclose(f);
	}
	fprintf(STDOUT,"need to compile current program\n");
	return 0;
}

rundesign(s)
char *s;
{
	int i,j,k;
	fprintf(STDOUT,"\nstart designs\n");
	fprintf(STDOUT,"design time=%d runs=%d n=%d processors=%d\ntiny=%.6e program=%s",
		destime,desruns,desn,desproc,tiny,program);
	fprintf(STDOUT," steps=%d",dessteps);
	fprintf(STDOUT," type=%c",*IVtag);
	if(dstart)fprintf(STDOUT," start=%s",dstart);
	fprintf(STDOUT," &\n");
	if(desn<=0) {
		fprintf(STDOUT,"\ndesign done\n");
		return;
	}
	designtodo=desn;
	designend=0;
	designstart=0;
	nproc=desproc;
	if(nproc>NPROC)nproc=NPROC;
	if(nproc<=0)return;
	for(k=0; k<nproc; k++) {
		if(desn<=0)break;
		desn--;
		startdes(k);
	}
}

jobdied(k)
{
	int i,j,n,m;
	char hd[100];
	char cmd[1000];
	char *p;
	char filename[100];
	char filebest[100];
	double vvv1,vvvbest,vvvb;
	if(job[k].id== -moments) {
		i=getsamples(momheader);
		if(checkmomerr())i=0;
		if(i<0)fprintf(STDOUT,"\nmoments done exact matrix\n");
		else fprintf(STDOUT,"\nmoments done total %d samples\n",i);
		fflush(STDOUT);
		moments=0;
		inprog=0;
	}
	for(i=0; i<nproc; i++) {
		if(design[i]== -job[k].id) {
			design[i]=0;
			designend++;
			job[k].id=getpid();
			p=job[k].com;
			for(j=0; p[j]&&p[j]!='/'; j++)hd[j]=p[j];
			hd[j]=0;
			for(j=0; p[j]&&strncmp(p+j,"-runs ",6); j++);
			n=atoi(p+j+6);
			runfile(filename,n,i);
			bestfile(filebest,n);
			m=getcontinuous(hd)+getdiscrete(hd);
			vvv1=getvvv(hd,filename,m,n,vvvcmd);
			fprintf(STDOUT,"%d/%d finish design of %s/%s, %s=%.12f\n",
				designend,designtodo,
				hd,filename,IVtag,vvv1);
			if(vvv1<=0) {
				sprintf(cmd,"%s/vtrace.%d",hd,i);
				printerror(cmd,"can't");
			}
			vvvbest=getvvv(hd,filebest,m,n,vvvcmd);
			if((vvvbest<0&&vvv1>0)||(vvv1>0&&vvv1<vvvbest)) {
				fprintf(STDOUT,"new best %s %s=%.12f to %.12f\n",
					filebest,IVtag,vvvbest,vvv1);
				move(hd,filename,filebest);
			}
			if(desn<=0&&designstart>=designtodo&&designend>=designtodo) {
				inprog=0;
				if(desn!=0||designstart!=designtodo||designend!=designtodo) {
					if(0)fprintf(STDOUT,"sync problem: desn=%d start=%d todo=%d end=%d\n",desn,designstart,designtodo,designend);
				}
				fprintf(STDOUT,"\ndesign done\n");
				fprintf(STDOUT,"%d designs for %d runs\n",
					designtodo,n);
				bestfile(filename,n);
				upgrade(hd,filename,n);
			}
			if(desn<=0)return;
			desn--;
			startdes(i);
			return;
		}
	}
}

desprint(k)
{
	int i,j;
	double ot;
	char fn[100];
	char hf[1024];
	char in[1024];
	FILE *f;
	char *p;
	char *alt=IVtag;
	j=job[k].id;
	for(i=0; i<nproc; i++)if(design[i]== -j)break;
	if(i<nproc) {
		sprintf(END(outlines)," design.%d",i);
		p=job[k].com;
		for(j=0; p[j]&&p[j]!='/'; j++)fn[j]=p[j];
		sprintf(fn+j,"/vtrace.%d",i);
		f=fopen(fn,"r");
		if(f==0)return;
		ot=0;
		*hf=0;
		for(i=j=0; fgets(in,sizeof in,f); j++) {
			if(strncmp(in,"h=",2)==0) {
				if(strcmp(hf,in+2)!=0)i=0;
				strcpy(hf,in+2);
				ot=0;
				continue;
			}
			if(strncmp(in,"ot=",3))continue;
			i++;
			ot=atof(in+3);
			if(in[3]==' ') {
				if(*hf=='d')alt="D";
				else if(*hf=='v')alt="IV";
				else if(*hf=='a')alt="A";
				else if(*hf=='p')alt="P";
				else if(*hf=='b')alt="B";
				else if(*hf=='c')alt="C";
				else if(*hf=='j')alt="J";
				else if(*hf=='e')alt="E";
				else if(*hf=='f')alt="F";
			}
		}
		fclose(f);
		if(*hf) {
			hf[strlen(hf)-1]=0;
			sprintf(END(outlines)," %s",hf);
		}
		sprintf(END(outlines)," %d steps %s=%.14f",i,alt,ot);
	}
}

startdes(index)
{
#define RANDTRY 100
	int i,j,k;
	char cmd[2048];
	char f1[100],f2[100];
	runfile(cmd,desruns,index); sprintf(f1,"%s/%s",header,cmd);
	sprintf(f2,"%s/vtrace.%d",header,index);
	sprintf(cmd,"%s/vtrace -tiny %.8e -program %s -runs %d",header,tiny,program,desruns);
	for(i=0; slib[i]; i++)sprintf(END(cmd)," -lib %s",slib[i]);
	sprintf(END(cmd)," -time %d",destime);
	sprintf(END(cmd)," -steps %d",dessteps);
	sprintf(END(cmd)," -type %c",*IVtag);
	if(index==0&&moviecount)sprintf(END(cmd)," -movie %d",moviecount);
	if(dstart) {
		if(*dstart!='/')sprintf(END(cmd)," %s/%s",header,dstart);
		else sprintf(END(cmd)," %s",dstart);
	}
	designstart++;
	design[index]= -start(cmd,0,f1,f2,desprint);
	inprog="design";
	return 0;
}


move(hd,f1,f2)
char *hd,*f1,*f2;
{
	char in2[1024];
	char in1[1024];
	sprintf(in2,"%s/%s",hd,f2); unlink(in2);
	sprintf(in1,"%s/%s",hd,f1); link(in1,in2);
	unlink(in1);
}

EXIT(n)
{
	int i;
	for(i=0; i<NJOB; i++) {
		if(job[i].id&&STRCMP(job[i].com,"input daemon")==0) {
			kill(job[i].id,SIGNAL2);
			continue;
		}
		if(job[i].id&&job[i].id!=pid)kill(job[i].id,SIGNAL1);
	}
	fakewait();
	if(*infile)unlink(infile);
	exit(n);
}

killdesign(s)
char *s;
{
	int i,j,k;
	if(strncmp(s,"design.",7)==0) {
		killdi(atoi(s+7));
		return;
	}
	abortdes();
}

abortdes()
{
	int k;
	desn=designtodo=0;
	fprintf(STDOUT,"aborting designs\n");
	fflush(STDOUT);
	inprog=0;
	for(k=0; k<nproc; k++)killdi(k);
}

killdi(index)
{
	int i,j,k;
	if(index>=nproc||index<0)return;
	fakewait();
	if(design[index]<0&&kill(-design[index],0)==0) {
		for(i=0; i<NJOB; i++) {
			if(job[i].id== -design[index])break;
		}
		if(i<NJOB)makequit(job[i].id);
	}
}

getsamples(hd)
char *hd;
{
	char filename[100],in[1024];
	int i,j,k;
	FILE *f;
	sprintf(filename,"%s/moments.h",hd);
	if((f=fopen(filename,"r"))==0) {
		return 0;
	}
	i=0;
	while(fgets(in,sizeof in,f)) {
		if(strncmp(in,"#define SAMPLES ",16)==0) {
			i=atoi(in+16);
		}
		else if(strncmp(in,"#define EXACT ",14)==0) {
			i= -1; /* exact */
		}
	}
	fclose(f);
	return i;
}

checkmomerr()
{
	FILE *f;
	int i,j,k;
	char in[1024];
	sprintf(in,"%s/moments.2",momheader);
	f=fopen(in,"r");
	if(f==0)return 1;
	while(fgets(in,sizeof in,f)) {
		if(strncmp(in,"moments:",8)==0) {
			fprintf(STDOUT,"something wrong in moments\n");
			fprintf(STDOUT,"%s",in);
			fclose(f);
			return 1;
		}
	}
	fclose(f);
	sprintf(in,"%s/moments.h",momheader);
	f=fopen(in,"r");
	if(f==0)return 1;
	while(fgets(in,sizeof in,f)) {
		if(strncmp(in,"#define SMALLEIGEN",18)==0 && atof(in+18) <= 0) {
			fprintf(STDOUT,"\nWarning: computed moments matrix has negative eigenvalue %s", in+18);
			fprintf(STDOUT,"I-optimizing design may be unreliable.  (type \"eigen\" for info).\n");
		}
	}
	fclose(f);
	return 0;
}

outgrep(s)
char *s;
{
	int i,j,k;
	char *p,*q,*r;
	for(p=s; *p; p=q) {
		for(q=p; *q&&*q!='\n'; q++);
		for(r=p; r<q; r++) {
			for(k=0; k<ngrep; k++) {
				if(strncmp(grepstring[k],r,strlen(grepstring[k]))==0) {
					for(r=p; r<q; r++)putc(*r,STDOUT);
					putc('\n',STDOUT);
					goto xx;
				}
			}
		}
xx:
		if(*q)q++;
	}
}

runfile(s,n,i) char *s; { sprintf(s,"%s.%d.%d",filehead,n,i); }
bestfile(s,n) char *s; { sprintf(s,"%s.%d.best",filehead,n); }

printerror(fn,s)
char *fn,*s;
{
	FILE *f;
	char in[1024];
	if(f=fopen(fn,"r")) {
		while(fgets(in,sizeof in,f)) {
			if(strncmp(in,s,strlen(s))==0) {
				fprintf(STDOUT,"error was:\n");
				fprintf(STDOUT,"%s",in);
				fclose(f);
				return;
			}
		}
		fclose(f);
	}
}

cleanup()
{
	char cmd[1000];
	if(noheader()) {
		return;
	}
	sprintf(cmd,"rm -f %s/*.h %s/*.o %s/vtrace %s/vvv %s/random %s/interp %s/moments %s/moments.1 %s/moments.2 %s/moments.prog %s/vtrace.*",
		header,header,header,header,header,header,header,
		header,header,header,header);
	SYSTEM(cmd);
	sprintf(cmd,"rm -f %s/[vdapbejcf].*.*",header);
	SYSTEM(cmd);
	sprintf(cmd,"rm -f %s/exam.file %s/a.out %s/core %s/tmp*",header,header,header,header);
	SYSTEM(cmd);
	touch("esse.program"); touch("esse.program2"); touch("esse.program3");
	fprintf(STDOUT,"cleanup complete for %s\n",header);
	sleep(1); /* for suns hanging mystery problem */
}

touch(s)
char *s;
{
	int i,f;
	char in[1000];
	sprintf(in,"%s/%s",header,s);
	if(stat(in,&statbuf))return;
	if(statbuf.st_size==0) {
		creat(in,0666);
		return;
	}
	f=open(in,2);
	if(f<0)return;
	if(read(f,&i,1)==1) {
		lseek(f,0L,0);
		write(f,&i,1);
	}
	close(f);
}

upgrade(h,b,n)
char *h,*b;
{
	double vvv,vvvb;
	char *getprogtag();
	int i,j,k,m;
	char longname[100],hlongname[100],hb[100];
	m=getcontinuous(h)+getdiscrete(h);
	sprintf(longname,"%s.%d.%d.%s",filehead,m,n,getprogtag(h,0));
	sprintf(hlongname,"%s/%s",h,longname);
	sprintf(hb,"%s/%s",h,b);
	vvvb=getvvv(h,b,m,n,vvvcmd);
	fprintf(STDOUT,"%s has %s=%.12f\n",hb,IVtag,vvvb);
	fprintf(STDOUT,"\tcheck %s/lib.a\n",h);
	arx(h,longname);
	i=stat(hlongname,&statbuf);
	vvv=getvvv(h,longname,m,n,vvvcmd);
	if(i==0)fprintf(STDOUT,"\t%s saved has %s=%.12f\n",hlongname,IVtag,vvv);
	else fprintf(STDOUT,"\tnothing found\n");
	if(vvvb>0&&(vvvb<vvv||vvv<=0)) {
		if(i==0)fprintf(STDOUT,"\treplacing %s\n",hlongname);
		else fprintf(STDOUT,"\tsaving %s\n",hlongname);
		unlink(hlongname);
		link(hb,hlongname);
		if(i==0)arr(h,longname); else arq(h,longname);
		unlink(hlongname);
		goto summary;
	}
	unlink(hlongname);
	fprintf(STDOUT,"\t%s/lib.a not changed\n",h);
summary:
	fprintf(STDOUT,"local best is %s\n",hb);
	for(i=0; i<desproc; i++) {
		sprintf(hb,"%s/%s.%d.%d",filehead,h,n,i);
		if(stat(hb,&statbuf)==0) {
			fprintf(STDOUT,"%s is last nonbest result from processor %d",
				hb,i);
			if(desproc>i+1)fprintf(STDOUT," etc");
			fprintf(STDOUT,"\n");
			break;
		}
	}
}

arx(h,f)
char *h,*f;
{
	char cmd[1000];
	sprintf(cmd,"ar x %s/lib.a %s/%s 2>/dev/null",h,h,f);
	SYSTEM(cmd);
}

arq(h,f)
char *h,*f;
{
	char cmd[1000];
	sprintf(cmd,"ar q %s/lib.a %s/%s",h,h,f);
	SYSTEM(cmd);
}

arr(h,f)
char *h,*f;
{
	char cmd[1000];
	sprintf(cmd,"ar r %s/lib.a %s/%s",h,h,f);
	SYSTEM(cmd);
}

okstuff()
{
	igprog=1;
	if(okdesign()==0) {
		igprog=0;
		return 0;
	}
	igprog=0;
	if(newff("vtrace","esse.program2")==0||
		newff("vtrace","moments.h")==0||
		newff("vvv","esse.program")==0||
		newff("interp","esse.program")==0||
		newff("vvv","moments.h")==0) {
		fprintf(STDOUT,"wrong or missing programs\n");
		fprintf(STDOUT,"set up for a design: at a minimum, 'design n=0'\n");
		return 0;
	}
	return 1;
}

newff(s1,s2)
char *s1,*s2;
{
	char f1[100],f2[100];
	sprintf(f1,"%s/%s",header,s1);
	sprintf(f2,"%s/%s",header,s2);
	return newer(f1,f2);
}

comptype(s)
char *s;
{
	if(STRCMP(s,"D")==0) {
		vvvcmd="-d";
		filehead="d";
		IVtag="D";
		return;
	}
	if(STRCMP(s,"A")==0) {
		vvvcmd="-a";
		filehead="a";
		IVtag="A";
		return;
	}
	if(STRCMP(s,"P")==0) {
		vvvcmd="-p";
		filehead="p";
		IVtag="P";
		return;
	}
	if(STRCMP(s,"B")==0) {
		vvvcmd="-b";
		filehead="b";
		IVtag="B";
		return;
	}
	if(STRCMP(s,"C")==0) {
		vvvcmd="-c";
		filehead="c";
		IVtag="C";
		return;
	}
	if(STRCMP(s,"J")==0) {
		vvvcmd="-j";
		filehead="j";
		IVtag="J";
		return;
	}
	if(STRCMP(s,"E")==0) {
		vvvcmd="-e";
		filehead="e";
		IVtag="E";
		return;
	}
	if(STRCMP(s,"F")==0) {
		vvvcmd="-f";
		filehead="f";
		IVtag="F";
		return;
	}
	vvvcmd="";
	filehead="v";
	IVtag="IV";
}

unwait()
{
	static int woffset;
	int i;
	FILE *f;
	char in[1024];
	if(stat(infile,&statbuf))return 0;
	if(offset>woffset)woffset=offset;
	if(statbuf.st_size>woffset) {
		f=fopen(infile,"r");
		if(f==0)return 0;
		fseek(f,woffset,0);
		i=0;
		while(fgets(in,sizeof in,f)) {
			if(strcmp(in,"unwait\n")==0)i=ftell(f);
		}
		woffset=ftell(f);
		fclose(f);
		if(i) {
			offset=i;
			return 1;
		}
	}
	return 0;
}

oidle(){}

negeigen()
{
	FILE *f;
	char in[1024];
	int i;
	sprintf(in,"%s/moments.h",header);
	f=fopen(in,"r");
	if(f==0)return;
	i=0;
	while(fgets(in,sizeof in,f)) {
		if(strncmp(in,"#define SAMPLES ",16)==0)i=atoi(in+16);
		else if(strncmp(in,"#define SMALLEIGEN",18)==0) {
			fprintf(STDOUT,"moments.h: %d samples; smallest eigenvalue %s",i,in+18);
			if (atof(in+18)<=0) {
				fprintf(STDOUT,"I-optimizing design may be unreliable because of negative eigenvalue.\n");
				fprintf(STDOUT,"\n\tIf there's no obvious reason that the model is faulty, try\n");
				fprintf(STDOUT,"\ttaking more samples;  or finally try recomputing\n");
				fprintf(STDOUT,"\tmoments.h without smoothing using -skipxmom and -skipsym:\n\n");
				fprintf(STDOUT,"\t!rm moments.h\n");
				fprintf(STDOUT,"\tquit\n");
				fprintf(STDOUT,"\t$ gosset -skipxmom -skipsym\n");
				fprintf(STDOUT,"\told\n\tcompile\n\tmoments n=...\n");
			}
		}
	}
	fclose(f);
}

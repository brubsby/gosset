#ifndef GOSSETSRC
#define GOSSETSRC ""
#endif
#ifndef CODELIB
#define CODELIB ""
#endif
typedef char VOID;
#define STDOUT outfd
#define DUMPST 0
#define DUMPCONSTR 0
#define TAGLEN 4
char *samplecv;
int cmatrix= -1;
char *program;
#define NSLIB 100
char *slib[NSLIB];
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "version.h"
struct momsym {
	char *odd;
	double *con;
	int ncon;
	struct symtab **st;
} momsym;
struct xmom {
	int inconstr; /* moment variable in constraint */
	double add,mul; /* from funmul funadd */
	int n; /* size of power array */
	double *moms;
	struct symtab *st;
} zeroxmom,*xmom;
int nxmom;
FILE *popen();
double *funmul,*funadd;
FILE *outfd;
int outfdpipe;
char *prompt;
int intrprec,intrfmin,intrstart,intruse,intrinvert;
#include "./math.h"
#include <ctype.h>

#define SMALL (1e-10)
#define NZ(x)  ((x)>SMALL||(x)<-SMALL)

#define NSTACK 100
FILE *stack[NSTACK];
int echo;
int discrvar=0; /* discrete counts as variable in deriv */
int nstack;
char *header;
FILE *interpfile;
char *cat(s1,s2)
char *s1,*s2;
{
	char *p;
	VOID *qmalloc();
	p=(char*)qmalloc(strlen(s1)+strlen(s2)+1);
	strcpy(p,s1); strcat(p,s2);
	return p;
}

FILE *writefile(s)
char *s;
{
	FILE *f;
	f=fopen(s,"w");
	if(f==0) {
		fprintf(STDOUT,"can't open %s for write\n",s);
		EXIT(1);
	}
	return f;
}

#define NGREP 32
#define GREPBUF 4000
char outlines[GREPBUF];
int grepdelta=30;
char *grepstring[NGREP];
int ngrep;
int greptime;
char *END(x)
char *x;
{
	while(*x++);
	return --x;
}

int debug;
int skipxmom;
int skipdet;
int skipsym;
int skipmix;
int skipconstr;
int skiplinear;
char *memberar,*memberfi;
#include "./parse.c"
struct set {
	int n;
	int *pow;
} zset;
struct tf {
	struct t *tf;
} *functs;
int nfuncts;
int npf; /* npr + nfuncts, for set operations */

#include "./symtab.c"

#define NLINES 10000
#define LINESIZE 16384
char *lines[NLINES+1];
int takeline= -1;

#include "./linear.c"
#include "./constr.c"
#include "./compile.c"
#include "./discrete.c"
#include "./cgeneral.c"
#include "./procon.c"
#include "./cdefines.c"
#include "./rmcon.c"
#include "./set.c"
#include "./cfunction.c"
#include "./progrenorm.c"
#include "./progregrad.c"
#include "./prograndom.c"
#include "./use.c"
int mainac;
char **mainav;
char *compiler="cc";
char *cflags=" -O";
char CC[100];
int moments;
int moviecount;
#include "./monitor.c"

#define OPT(v,s,low,high) if(lookup(s)) {\
	value=lookup(s)->val;\
	if(value<(low))value=(low);\
	if(value>(high))value=(high);\
	lookup(s)->mark++; \
	v=value;}
#define OPTPLUS(v,s,low,high) if(lookup(s)) {\
	value=lookup(s)->val;\
	if(value<(low))value=(low);\
	if(value>(high))value=(high);\
	lookup(s)->mark++; \
	v+=value;}
#define CHECKOPT(i) for(i=0; i<nsymtab; i++) \
	if(symtab[i].mark==0) { \
		fprintf(STDOUT,"unrecognized option %s=%f\n", \
			symtab[i].name,symtab[i].val); \
		break; \
	}
member(s)
char *s;
{
	char *p;
	for(p=s; *p!='('&&*p; p++);
	if(*p==0)return 0;
	if(memberar)free(memberar);
	memberar=STRDUP(s);
	memberfi=memberar+(p+1-s);
	memberar[p-s]=0;
	if(*memberfi&&memberfi[strlen(memberfi)-1]==')')
		memberfi[strlen(memberfi)-1]=0;
	return 1;
}

FILE *hfopen(s,m)
char *s,*m;
{
	char in[1024];
	if(header==0||*s=='/')return fopen(s,m);
	sprintf(in,"%s/%s",header,s);
	return fopen(in,m);
}

FILE *sunpopen(cmd)
char *cmd;
{
	char in[1024];
	/* nested popen's, add a garbage long cat at the end so that
	suns don't finish this one early and terminate to the wrong
	child */
	sprintf(in,"%s; echo ////; cat %s/gv.c",cmd,*GOSSETSRC?GOSSETSRC:".");
	return popen(in,"r");
}

readinput()
{
	char in[LINESIZE],*c,*cc;
	FILE *outfile;
	FILE *assign();
	int interp(),iv(),check(),(*funct)(),arch(),nop(),dcheck(),acheck();
	int dv(),av(),pv(),pcheck(),bcheck(),ccheck(),jcheck(),bv(),cv(),jv();
	int ev(),echeck(),fv(),fcheck();
	char *getprogtag();
	char *getprog(),*newprog();
	struct t *t;
	double value;
	int lineno;
	int i,j,k;
	char *myfgets();
	lines[NLINES]=in;
	stack[nstack++]=stdin;
eofloop:
	while(nstack==1?(unassign(),myfgets(in,sizeof in,stack[nstack-1])):
		fgets(in,sizeof in-100,stack[nstack-1])) {
rescan:
		if(*in&&in[strlen(in)-1]=='\n')in[strlen(in)-1]=0;
		if(echo)fprintf(STDOUT,"%s\n",in);
		if(*in==0)continue;
		if(takeline>=0) {
			cc=STRDUP(in);
			sprintf(in,"%d %s",(takeline+=10),cc);
			free(cc);
		}
		compline=NLINES;
		for(c=in; *c==' '; c++);
		for(cc=c; isdigit(*cc); cc++);
		if(cc>c&&(*cc==' '||*cc=='\t'||*cc==0)) {
			lineno=atoi(c);
			while(*cc==' ')cc++;
			if(lineno>=NLINES) {
				fprintf(STDOUT,"line number %d max\n",NLINES-1);
				continue;
			}
			if(lines[lineno])free(lines[lineno]);
			if(*cc) {
				lines[lineno]=STRDUP(cc);
			}
			else lines[lineno]=0;
			continue;
		}
		if(*cc=='!') {
			if(header==0) {
				fflush(stderr);
				fflush(STDOUT);
				SYSTEM(cc+1);
				fprintf(STDOUT,"!\n");
				continue;
			}
			c=(char*)qmalloc(strlen(header)+strlen(cc)+10);
			sprintf(c,"cd %s; %s",header,cc+1);
			SYSTEM(c);
			fprintf(STDOUT,"!\n");
			free(c);
			continue;
		}
		if(*cc=='<') {
			if(cc[1]=='#') {
				for(i=takeline=0; i<NLINES; i++)
					if(lines[i])takeline=i;
				cc++;
			}
			for(++cc; *cc==' '; cc++);
			if(*cc==0) {
				if(nstack>1) {
					fclose(stack[nstack-1]);
					nstack--;
				}
			}
			else {
				breakout(cc);
				stack[nstack]=hfopen(f[0],"r");
				if(stack[nstack])nstack++;
				else {
					fprintf(STDOUT,"can't open %s\n",f[0]);
					takeline= -1;
				}
				if(nstack>=NSTACK) {
					fprintf(STDOUT,"too many < depths\n");
					while(nstack>1)fclose(stack[--nstack]);
					takeline= -1;
				}
			}
			continue;
		}
		if(strlen(cc)>0) {
			c=STRDUP(cc);
			k=0;
			for(i=j=0; c[i]; i++) {
				if(c[i]=='|'||c[i]=='>') {
					if(k++==0)cc[j++]=' ';
				}
				cc[j++]=c[i];
			}
			cc[j]=0;
			free(c);
		}
		cmdbreakout(cc,header);
		if(STRCMP(f[0],"help")==0||STRCMP(f[0],"?")==0) {
			char *p,*q;
			assign(0);
			for(p=in; *p; p++)if(*p=='>'||*p=='|')break;
			if(*p)q=STRDUP(p); else q=0;
			if(header)sprintf(in,"cd %s; %s/help.sh",header,*GOSSETSRC?GOSSETSRC:"..");
			else sprintf(in,"%s/help.sh",*GOSSETSRC?GOSSETSRC:".");
			for(k=1; f[k]; k++) {
				strcat(in," ");
				strcat(in,f[k]);
			}
			if(q) {
				strcat(in," ");
				strcat(in,q);
				free(q);
			}
			fflush(STDOUT);
			fflush(stderr);
			system(in);
			continue;
		}
		outfile=assign(1);
		if(outfile)outfd=outfile;
		if(STRCMP(f[0],"compile")==0||STRCMP(f[0],"c")==0) {
			discrvar=0;
			if(compile())fprintf(STDOUT,"\ncompile done\n");
			continue;
		}
		if(STRCMP(f[0],"ucompile")==0) {
			discrvar=1;
			if(compile())fprintf(STDOUT,"\nucompile done\n");
			continue;
		}
		if(STRCMP(f[0],"prompt")==0) {
			if(f[1]==0) {
				free(prompt);
				prompt=STRDUP("");
			}
			else {
				strcpy(in,f[1]);
				strcat(in," ");
				free(prompt);
				prompt=STRDUP(in);
			}
			continue;
		}
		if(STRCMP(f[0],"list")==0||STRCMP(f[0],"l")==0) {
			if(noheader())continue;
			if(STRCMP(f[1],"all")==0||STRCMP(f[1],"dif")==0) {
				FILE *ff;
				int d;
				if(STRCMP(f[1],"dif")==0)d=1; else d=0;
				sprintf(in,"%s/program.log",header);
				ff=fopen(in,"r");
				if(ff==0) {
					fprintf(STDOUT,"can't read %s\n",in);
					goto listxx;
				}
				while(fgets(in,sizeof in,ff)) {
					if(d)diff(in,"p.");
					else {
						if(strncmp(in,"p.",2)!=0)
							fprintf(STDOUT,"\t");
						fprintf(STDOUT,"%s",in);
					}
				}
				if(d)diff(0,0);
				fclose(ff);
				goto listxx;
			}
			if(f[1])for(j=1; f[j]; j++) {
				FILE *ff;
				if(isarch(header,f[j])) {
					if(*f[j]=='/')sprintf(in,"ar tv %s",f[j]);
					else sprintf(in,"ar tv %s/%s",header,f[j]);
					ff=popen(in,"r");
					if(ff==0) {
						fprintf(STDOUT,"can't execute %s\n",in);
						goto listxx;
					}
					while(fgets(in,sizeof in,ff)) {
						fprintf(STDOUT,"%s",in);
					}
					pclose(ff);
					continue;
				}
				if(member(f[j])) {
					listmember(0);
					continue;
				}
				if(strlen(f[j])!=TAGLEN) {
					if(listmember(f[j]))continue;
					fprintf(STDOUT,"program.log tags are %d characters\n",TAGLEN);
					goto listxx;
				}
				sprintf(in,"%s/program.log",header);
				ff=fopen(in,"r");
				if(ff==0) {
					fprintf(STDOUT,"can't read %s\n",
						in);
					continue;
				}
				while(fgets(in,sizeof in,ff)) {
					if(strncmp(in,"p.",2)!=0)continue;
					for(c=in+2; *c&&*c!='.'; c++);
					if(*c++!='.')continue;
					while(*c&&*c!='.')c++;
					if(*c++!='.')continue;
					if(strncmp(c,f[j],TAGLEN))continue;
					fprintf(STDOUT,"%s",in);
					k=0;
					while(fgets(in,sizeof in,ff)) {
						if(*in)in[strlen(in)-1]=0;
						if(strncmp(in,"p.",2)==0)
							break;
						k+=10;
						fprintf(STDOUT,"%d %s\n",
							k,in);
					}
					goto listplend;
				}
				if(listmember(f[j]))continue;
				fprintf(STDOUT,"program p.*.%s not found\n",
					f[j]);
listplend:
				fclose(ff);
			}
			else list(STDOUT,1);
listxx:
			continue;
		}
		if(STRCMP(f[0],"delete")==0) {
			j=0; k=NLINES-1;
			if(f[1]&&f[2]&&f[3]) {
derr:
				fprintf(STDOUT,"delete [n1 [n2]]\n");
				continue;
			}
			parsecmd=0;
			if(f[1]) {
				t=expr(f[1]);
				if(t==0)goto derr;
				j=k=evalt(t);
				freet(t);
			}
			if(f[1]&&f[2]) {
				t=expr(f[2]);
				if(t==0)goto derr;
				k=evalt(t);
				freet(t);
			}
			if(j<0||j>k||k>=NLINES)goto derr;
			for(i=j; i<=k; i++)if(lines[i]) {
				free(lines[i]);
				lines[i]=0;
			}
			continue;
		}
		if(STRCMP(f[0],"write")==0||STRCMP(f[0],"w")==0) {
			list(STDOUT,0);
			continue;
			}
		if(STRCMP(f[0],"quit")==0||STRCMP(f[0],"q")==0) {
			goto quitting;
		}
		if(STRCMP(f[0],"renum")==0) {
			renum(cc);
			continue;
		}
		if(STRCMP(f[0],"cd")==0) {
			extern char *inprog;
			if(inprog) {
				fprintf(STDOUT,"can't 'cd' away when %s in progress\n",
					inprog);
				continue;
			}
			if(f[1]&&f[1][0]) {
				for(i=0; f[1][i]; i++)if(f[1][i]=='/')break;
				if(f[1][i]) {
					fprintf(STDOUT,"no slashes in directory tag please\n");
					continue;
				}
			}
			if(header)free(header);
			header=0;
			if(f[1]==0)continue;
			header=STRDUP(f[1]);
			i=0;
			if(stat(header,&statbuf))i=mkdir(header,0755);
			else if((statbuf.st_mode&S_IFDIR)==0)i=1;
			if(i) {
				fprintf(STDOUT,"can't create or reuse %s\n",header);
				free(header);
				header=0;
			}
			fprintf(STDOUT,"\ndirectory=%s\n",header?header:"");
			for(i=0; i<NSLIB; i++)if(slib[i]) {
				free(slib[i]);
				slib[i]=0;
			}
			if(*CODELIB==0)sprintf(in,"%s/../codelib.a",header);
			else sprintf(in,"%s/codelib.a",CODELIB);
			slib[0]=STRDUP(in);
			sprintf(in,"%s/esse.program3",header);
			if(stat(in,&statbuf)==0)fprintf(STDOUT,"'old' retrieves old program\n");
			sprintf(in,"%s/program.log",header);
			if(stat(in,&statbuf)==0)fprintf(STDOUT,"'old aaaa' thru 'old %s' retrieves an older program\n",getprogtag(header,0));
			continue;
		}
		if(STRCMP(f[0],"status")==0||STRCMP(f[0],"s")==0) {
			i=greptime; greptime=0;
			jobstat();
			greptime=i;
			continue;
		}
		if(STRCMP(f[0],"old")==0) {
			if(noheader())continue;
			if(f[1]&&f[2]==0) {
				FILE *ff;
				if(strlen(f[1])!=TAGLEN) {
					fprintf(STDOUT,"program.log tags are %d characters\n",TAGLEN);
					continue;
				}
				sprintf(in,"%s/program.log",header);
				ff=fopen(in,"r");
				if(ff==0) {
					fprintf(STDOUT,"can't read %s\n",
						in);
					continue;
				}
				while(fgets(in,sizeof in,ff)) {
					if(strncmp(in,"p.",2)!=0)continue;
					for(c=in+2; *c&&*c!='.'; c++);
					if(*c++!='.')continue;
					while(*c&&*c!='.')c++;
					if(*c++!='.')continue;
					if(strncmp(c,f[1],TAGLEN))continue;
					fprintf(STDOUT,"%s",in);
					k=0;
					for(i=0; i<NLINES; i++) {
						if(lines[i])free(lines[i]);
						lines[i]=0;
					}
					while(fgets(in,sizeof in,ff)) {
						if(*in)in[strlen(in)-1]=0;
						if(strncmp(in,"p.",2)==0)
							break;
						k+=10;
						lines[k]=STRDUP(in);
					}
					fprintf(STDOUT,"last line %d\n",k);
					goto plend;
				}
				fprintf(STDOUT,"program p.*.%s not found\n",
					f[1]);
plend:
				fclose(ff);
				continue;
			}
			sprintf(in,"%s/esse.program3",header);
			if(stat(in,&statbuf)) {
				fprintf(STDOUT,"%s not found\n",in);
				continue;
			}
			for(i=0; i<NLINES; i++)if(lines[i]) {
				free(lines[i]);
				lines[i]=0;
			}
			sprintf(in,"<#esse.program3",f[0]);
			goto rescan;
		}
		if(STRCMP(f[0],"moments")==0||STRCMP(f[0],"m")==0) {
			if(!okmoments())continue;
			clearsymtab();
			parsecmd=ASSIGN;
			breakout(cc);
			for(k=1; f[k]; k++) {
				struct t *t;
				t=expr(f[k]);
				if(t==0) {
					fprintf(STDOUT,"%s\n\tcan't parse %s\n",
						cc,f[k]);
					continue;
				}
				if(t->op!=EQ) {
					freet(t);
					fprintf(STDOUT,"%s: expect keyword=expression\n",
						f[k]);
mkeyword:
					fprintf(STDOUT,"\tkeywords: time, n, sym\n");
					goto mxx;
				}
				freet(t);
			}
			momtime=MOMTIME; momiter=MOMITER; momsymmetry=MOMSYMMETRY;
			OPT(momtime,"time",0,1<<30);
			OPT(momiter,"n",0,1<<30);
			OPT(momsymmetry,"sym",0,1e7);
			CHECKOPT(i);
			if(i<nsymtab)goto mkeyword;
			if(makemoments(cc)&&(i=runmoments(cc)))moments= -i;
			else moments=0;
mxx:
			continue;
		}
		if(STRCMP(f[0],"design")==0||STRCMP(f[0],"d")==0) {
			if(!okdesign())continue;
			clearsymtab();
			parsecmd=ASSIGN;
			breakout(cc);
			assign(0);
			if(program)free(program);
			i=0;
			moviecount=0;
			for(k=1; f[k]; k++)if(strncmp(f[k],"start=",6)==0)i++;
			program=getprog(header,i);
			if(dstart)free(dstart);
			dstart=0;
			for(k=1; f[k]; k++) {
				struct t *t;
				if(strncmp(f[k],"program=",8)==0) {
					program=newprog(f[k]+8,program);
					continue;
				}
				if(strncmp(f[k],"start=",6)==0) {
					if(dstart)free(dstart);
					dstart=0;
					if(f[k][6]==0)continue;
					dstart=STRDUP(f[k]+6);
					continue;
				}
				if(strncmp(f[k],"type=",5)==0) {
					switch(f[k][5]) {
					case 'v':
					case 'V':
					case 'i':
					case 'I':
					case 0:
						comptype("");
						continue;
					case 'D':
					case 'd':
						comptype("D");
						continue;
					case 'A':
					case 'a':
						comptype("A");
						continue;
					case 'P':
					case 'p':
						comptype("P");
						continue;
					case 'B':
					case 'b':
						comptype("B");
						continue;
					case 'C':
					case 'c':
						comptype("C");
						continue;
					case 'J':
					case 'j':
						comptype("J");
						continue;
					case 'E':
					case 'e':
						comptype("E");
						continue;
					case 'F':
					case 'f':
						comptype("F");
						continue;
					}
					fprintf(STDOUT,"bad type %s\n",f[k]);
					goto dxx;
				}
				if(strncmp(f[k],"movie=",6)==0) {
					moviecount=atoi(f[k]+6);
					continue;
				}
				t=expr(f[k]);
				if(t==0) {
					fprintf(STDOUT,"%s\n\tcan't parse %s\n",
						cc,f[k]);
					goto dxx;
				}
				if(t->op!=EQ) {
					fprintf(STDOUT,"%s: expect keyword=expression\n",
						f[k]);
					dkeyword();
					freet(t);
					goto dxx;
				}
				freet(t);
			}
			j='v';
			if(*IVtag=='D')j='d';
			else if(*IVtag=='A')j='a';
			else if(*IVtag=='P')j='p';
			else if(*IVtag=='B')j='b';
			else if(*IVtag=='C')j='c';
			else if(*IVtag=='J')j='j';
			else if(*IVtag=='E')j='e';
			else if(*IVtag=='F')j='f';
			for(i=0; program[i]; i++) {
				if(program[i]=='V') {
					program[i]=j;
					if(j=='p')j='P';
				}
				else if(program[i]=='+'&&j=='P')j='p';
			}
			nfunctions=getfunctions(header);
			desruns=DESEXTRA+nfunctions;
			destime=DESTIME;
			desproc=DESPROC;
			desn=DESN;
			tiny=TINY;
			dessteps=DESSTEPS;
			switch(*IVtag) {
			case 'B': case 'C': case 'E': case 'F': case 'J':
				dessteps/=10;
			}
			OPT(destime,"time",0,1<<30);
			OPT(desruns,"runs",0,1<<30);
			OPT(desn,"n",0,1<<30);
			OPT(desproc,"processors",1,1<<30);
			value=0;
			OPTPLUS(desruns,"extra",0,1<<30);
			OPT(tiny,"tiny",1e-20,.005);
			OPT(dessteps,"steps",0,1<<30);
			CHECKOPT(i);
			if(i<nsymtab) {
				dkeyword();
				continue;
			}
			if(desruns<nfunctions) {
				fprintf(STDOUT,"runs %d smaller than model size %d\n",desruns,nfunctions);
				goto dxx;
			}
			if(makevvv(cc)==0)continue;
			if(makevtrace(cc)==0)continue;
			if(makeinterp(cc)==0)continue;
			rundesign(cc);
dxx:
			continue;
		}
		if(STRCMP(f[0],"kill")==0) {
			for(k=1; f[k]; k++) {
				if(STRCMP(f[k],"moments")==0) {
					if(moments>=0)continue;
					i= -moments;
					if(kill(i,0)==0) {
						makequit(i);
					}
					continue;
				}
				if(strncmp(f[k],"design",6)==0) {
					killdesign(f[k]);
					continue;
				}
				fprintf(STDOUT,"don't recognize '%s'\n",f[k]);
				fflush(STDOUT);
			}
			continue;
		}
		if(STRCMP(f[0],"watch")==0) {
			ngrep=0;
			grepdelta=30;
			for(k=1; k<NGREP&&f[k]; k++) {
				if(strcmp(f[k],"off")==0)continue;
				if(strncmp(f[k],"time=",5)==0) {
					struct t *t;
					parsecmd=0;
					clearsymtab();
					t=expr(f[k]+5);
					if(t) {
						grepdelta=evalt(t);
						if(grepdelta<10)grepdelta=10;
						if(grepdelta>(1<<24))grepdelta=(1<<24);
						freet(t);
						fprintf(STDOUT,"watch time=%d\n",grepdelta);
						continue;
					}
				}
				if(grepstring[ngrep])free(grepstring[ngrep]);
				grepstring[ngrep++]=STRDUP(f[k]);
			}
			greptime=time(0);
			if(ngrep==0) {
				greptime=0;
				for(i=0; i<ngrep; i++)if(grepstring[i])free(grepstring[i]);
				fprintf(STDOUT,"watch off\n");
			}
			continue;
		}
		if(STRCMP(f[0],"compiler")==0) {
			if(f[1]==0)fprintf(STDOUT,"compiler is '%s'\n",compiler);
			else compiler=STRDUP(cc+9);
			sprintf(CC,"%s -c%s",compiler,cflags);
			continue;
		}
		if(STRCMP(f[0],"cflags")==0) {
			if(f[1]==0) {
				fprintf(STDOUT,"cflags: '%s'\n",cflags);
				fprintf(STDOUT,"use cflags none to clear\n");
			}
			else if(f[1][0]!='-')cflags="";
			else cflags=STRDUP(cc+6);
			sprintf(CC,"%s -c%s",compiler,cflags);
			continue;
		}
		if(STRCMP(f[0],"examine")==0) {
			int twait;
			if(noheader())continue;
			if(f[1]==0) {
				f[1]=STRDUP("design");
				if(f[2])free(f[2]);
				f[2]=0;
			}
			twait=20;
			for(k=2; k<=3&&f[k]; k++) {
				if(strncmp(f[k],"time=",5)==0) {
					twait=atof(f[k]+5);
					if(twait<0)twait=0;
					if(twait>(1<<30))twait=1<<30;
					break;
				}
			}
			twait+=time(0);
			if(strncmp(f[1],"design",6)) {
				fprintf(STDOUT,"don't recognize '%s'\n",f[1]);
				continue;
			}
			strcpy(in,"exam.file");
			if(f[k])strcpy(in,f[5-k]);
			else if(f[2])strcpy(in,f[2]);
			for(i=0; in[i]; i++)if(in[i]=='=') {
				fprintf(STDOUT,"bad keyword %s. time=?\n",in);
				break;
			}
			if(in[i])continue;
			c=examdesign(f[1],in);
			if(c==0) {
				fprintf(STDOUT,"unsuccessful\n");
				continue;
			}
			fprintf(STDOUT,"waiting up to %d seconds for %s to appear:\n",twait-time(0),c);
			while(time(0)<twait&&stat(c,&statbuf)) {
				oidle();
				terminate();
				dogreps();
				if(inprog==0)break;
			}
			if(stat(c,&statbuf)) {
				fprintf(STDOUT,"nothing showed up yet in %s, back to you!\n",c);
				continue;
			}
			sprintf(in,"-%s/vvv %s %s",header,vvvcmd,c);
			SYSTEM(in);
			sprintf(in,"-%s/interp %s",header,c);
			SYSTEM(in);
			continue;
		}
		if(STRCMP(f[0],"wait")==0) {
			while(inprog) {
				terminate();
				oidle();
				dogreps();
				if(unwait())break;
			}
			continue;
		}
		if(STRCMP(f[0],"unwait")==0) {
			continue;
		}
		if(STRCMP(f[0],"cleanup")==0) {
			if(STRCMP(f[1],"all")==0) {
				FILE *ff;
				if(header!=0) {
					fprintf(STDOUT,"you must be in the base directory to cleanup all\n");
					continue;
				}
				ff=sunpopen("ls -d */esse.program");
				if(ff==0) {
					fprintf(STDOUT,"nothing found\n");
					continue;
				}
				while(fgets(in,sizeof in,ff)) {
					if(strncmp(in,"////",4)==0)break;
					for(i=0; in[i]&&in[i]!='/'; i++);
					if(in[i]==0) {
						fprintf(STDOUT,"funny file %s\n",
						in);
						continue;
					}
					in[i]=0;
					header=in;
					cleanup();
					header=0;
				}
				pclose(ff);
				fprintf(STDOUT,"cleanup all complete\n");
				continue;
			}
			cleanup();
			continue;
		}
		if(STRCMP(f[0],"search")==0) {
			if(noheader())continue;
			if(f[1]==0) {
				fprintf(STDOUT,"search");
				for(i=0; slib[i]; i++) {
					if(strncmp(slib[i],header,strlen(header))==0&&slib[i][strlen(header)]=='/')
					fprintf(STDOUT," %s",slib[i]+strlen(header)+1);
					else fprintf(STDOUT," %s",slib[i]);
				}
				fprintf(STDOUT,"\n");
				continue;
			}
			for(k=1; f[k]; k++) {
				if(*f[k]=='/')sprintf(in,"%s",f[k]);
				else sprintf(in,"%s/%s",header,f[k]);
				free(f[k]);
				f[k]=STRDUP(in);
				if(stat(f[k],&statbuf)) {
					fprintf(STDOUT,"search: can't find %s\n",f[k]);
					fprintf(STDOUT,"search libraries unchanged\n");
					break;
				}
			}
			if(f[k])continue;
			if(k>=NSLIB) {
				fprintf(STDOUT,"too many libraries >=%d\n",
					NSLIB);
				continue;
			}
			for(i=0; slib[i]; i++)free(slib[i]);
			for(k=1; f[k]; k++)slib[k-1]=STRDUP(f[k]);
			slib[k-1]=0;
			continue;
		}
		if(STRCMP(f[0],"interp")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			clearsymtab();
			parsecmd=ASSIGN;
			for(k=1; f[k]; k++) {
				struct t *t;
				t=expr(f[k]);
				if(t==0)break;
				if(t->op!=EQ) {
					freet(t);
					break;
				}
				freet(t);
			}
			intrprec=4;
			intrfmin=1;
			intrstart=0;
			intruse=0;
			intrinvert=0;
			i=0;
			OPT(intrprec,"precision",0,20)
				else i++;
			OPT(intrfmin,"fieldmin",1,100);
			OPT(intrstart,"start",-99999,99999);
			OPT(intruse,"use",-99999,99999);
			OPT(intrinvert,"invert",0,1);
			if(i&&intrinvert)intrprec=7;
			CHECKOPT(i);
			if(i<nsymtab) {
				fprintf(STDOUT,"interp keywords: precision, fieldmax, fieldmin, start, use, invert\n");
				continue;
			}
			funct=interp;
			goto filearchk;
filearch:
			k=1;
filearchk:
			if(noheader())continue;
			if(f[k]==0) {
				if(desruns==0) {
					fprintf(STDOUT,"need filename\n");
					continue;
				}
				sprintf(in,"%s.%d.best",filehead,desruns);
				f[k]=STRDUP(in);
				f[k+1]=0;
			}
			for(; f[k]; k++) {
				if(member(f[k])) {
					if(*memberar=='/')
					sprintf(in,"ar x %s %s/%s",memberar,header,memberfi);
					else
					sprintf(in,"ar x %s/%s %s/%s",header,memberar,header,memberfi);
					SYSTEM(in);
					sprintf(in,"%s/%s",header,memberfi);
					(*funct)(in);
					if(funct!=nop)unlink(in);
					continue;
				}
				if(*f[k]=='/')sprintf(in,"%s",f[k]);
				else
				sprintf(in,"%s/%s",header,f[k]);
				if(stat(in,&statbuf)) {
					if(stat(f[k],&statbuf))strcpy(in,f[k]);
				}
				if(stat(in,&statbuf)==0) {
					(*funct)(in);
					continue;
				}
				sprintf(in,"ar x %s/lib.a %s/%s",
					header,header,f[k]);
				SYSTEM(in);
				sprintf(in,"%s/%s",header,f[k]);
				(*funct)(in);
				if(funct!=nop)unlink(in);
			}
			continue;
		}
		if(STRCMP(f[0],"iv")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=iv;
			goto filearch;
		}
		if(STRCMP(f[0],"dv")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=dv;
			goto filearch;
		}
		if(STRCMP(f[0],"av")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=av;
			goto filearch;
		}
		if(STRCMP(f[0],"pv")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=pv;
			goto filearch;
		}
		if(STRCMP(f[0],"bv")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=bv;
			goto filearch;
		}
		if(STRCMP(f[0],"cv")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=cv;
			goto filearch;
		}
		if(STRCMP(f[0],"jv")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=jv;
			goto filearch;
		}
		if(STRCMP(f[0],"ev")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=ev;
			goto filearch;
		}
		if(STRCMP(f[0],"fv")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=fv;
			goto filearch;
		}
		if(STRCMP(f[0],"get")==0) {
			funct=nop;
			goto filearch;
		}
		if(STRCMP(f[0],"check")==0||STRCMP(f[0],"icheck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=check;
			goto filearch;
		}
		if(STRCMP(f[0],"dcheck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=dcheck;
			goto filearch;
		}
		if(STRCMP(f[0],"acheck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=acheck;
			goto filearch;
		}
		if(STRCMP(f[0],"pcheck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=pcheck;
			goto filearch;
		}
		if(STRCMP(f[0],"bcheck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=bcheck;
			goto filearch;
		}
		if(STRCMP(f[0],"ccheck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=ccheck;
			goto filearch;
		}
		if(STRCMP(f[0],"jcheck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=jcheck;
			goto filearch;
		}
		if(STRCMP(f[0],"echeck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=echeck;
			goto filearch;
		}
		if(STRCMP(f[0],"fcheck")==0) {
			if(!okstuff())continue;
			cmdbreakout(cc,header);
			assign(0);
			funct=fcheck;
			goto filearch;
		}
		if(STRCMP(f[0],"tag")==0) {
			if(noheader())continue;
			fprintf(STDOUT,"tag of program would be '%s'\n",
				getprogtag(header,"unknown"));
			continue;
		}
		if(STRCMP(f[0],"trace")==0||STRCMP(f[0],"t")==0) {
			if(noheader())continue;
			if(f[1]==0) {
				if(nproc>0) {
					for(i=0; i<nproc; i++) {
						sprintf(in,"%d",i);
						tracedesign(in);
					}
				}
				else tracedesign("0");
			}
			else for(k=1; f[k]; k++)tracedesign(f[k]);
			continue;
		}
		if(STRCMP(f[0],"version")==0) {
			fprintf(STDOUT,"gosset version %d\n",Version);
			continue;
		}
		if(STRCMP(f[0],"echo")==0) {
			for(k=0; f[k]; k++)fprintf(STDOUT,"%s%s",k?" ":"",f[k]);
			fprintf(STDOUT,"\n");
			continue;
		}
		if(STRCMP(f[0],"eigen")==0) {
			if(!okmoments())continue;
			cmdbreakout(cc,header);
			assign(0);
			negeigen();
			continue;
		}
		fprintf(STDOUT,"'%s' invalid command\n",in);
	}
	if(nstack>1) {
		fclose(stack[--nstack]);
		if(takeline>=0)fprintf(STDOUT,"last line %d\n",takeline);
		takeline= -1;
		goto eofloop;
	}
quitting:
	if(comperr)EXIT(1);
	EXIT(0);
}

list(f,numbers)
FILE *f;
{
	int i;
	if(numbers==0) {
		for(i=0; i<NLINES; i++)if(lines[i])fprintf(f,"%s\n",lines[i]);
		return;
	}
	for(i=0; i<NLINES; i++)if(lines[i])fprintf(f,"%d %s\n",i,lines[i]);
}

writeesse(ff)
FILE *ff;
{
	int i;
	for(i=0; i<NLINES; i++) {
		if(lines[i]==0)continue;
		breakout(lines[i]);
		if(STRCMP(f[0],"start")==0)continue;
		if(STRCMP(f[0],"use")==0)continue;
		fprintf(ff,"%s\n",lines[i]);
	}
}

writeesse2(ff)
FILE *ff;
{
	int i;
	for(i=0; i<NLINES; i++) {
		if(lines[i]==0)continue;
		breakout(lines[i]);
		if(STRCMP(f[0],"start")==0)continue;
		fprintf(ff,"%s\n",lines[i]);
	}
}

writeesse3(ff)
FILE *ff;
{
	int i;
	for(i=0; i<NLINES; i++) {
		if(lines[i]==0)continue;
		fprintf(ff,"%s\n",lines[i]);
	}
}

cmpesse(ff)
FILE *ff;
{
	int i,j,k;
	char *g[NFIELDS];
	char in[4096];
	for(i=0; i<NLINES; i++) {
		if(lines[i]==0)continue;
		breakout(lines[i]);
		if(STRCMP(f[0],"start")==0)continue;
		if(STRCMP(f[0],"use")==0)continue;
		if(fgets(in,sizeof in,ff)==0)return 1;
		for(j=0; f[j]; j++)g[j]=STRDUP(f[j]);
		if(*in&&in[strlen(in)-1]=='\n')in[strlen(in)-1]=0;
		breakout(in);
		for(k=0; k<j; k++)if(STRCMP(f[k],g[k])) {
			for(k=0; k<j; k++)if(g[k])free(g[k]);
			return 1;
		}
		for(k=0; k<j; k++)if(g[k])free(g[k]);
		if(f[j]!=0)return 1;
	}
	if(fgets(in,sizeof in,ff))return 1;
	return 0;
}

cmpesse2(ff)
FILE *ff;
{
	int i,j,k;
	char *g[NFIELDS];
	char in[4096];
	for(i=0; i<NLINES; i++) {
		if(lines[i]==0)continue;
		breakout(lines[i]);
		if(STRCMP(f[0],"start")==0)continue;
		if(fgets(in,sizeof in,ff)==0)return 1;
		for(j=0; f[j]; j++)g[j]=STRDUP(f[j]);
		if(*in&&in[strlen(in)-1]=='\n')in[strlen(in)-1]=0;
		breakout(in);
		for(k=0; k<j; k++)if(STRCMP(f[k],g[k])) {
			for(k=0; k<j; k++)if(g[k])free(g[k]);
			return 1;
		}
		for(k=0; k<j; k++)if(g[k])free(g[k]);
		if(f[j]!=0)return 1;
	}
	if(fgets(in,sizeof in,ff))return 1;
	return 0;
}

cmpesse3(ff)
FILE *ff;
{
	int i,j,k;
	char *g[NFIELDS];
	char in[4096];
	for(i=0; i<NLINES; i++) {
		if(lines[i]==0)continue;
		breakout(lines[i]);
		if(fgets(in,sizeof in,ff)==0)return 1;
		for(j=0; f[j]; j++)g[j]=STRDUP(f[j]);
		if(*in&&in[strlen(in)-1]=='\n')in[strlen(in)-1]=0;
		breakout(in);
		for(k=0; k<j; k++)if(STRCMP(f[k],g[k])) {
			for(k=0; k<j; k++)if(g[k])free(g[k]);
			return 1;
		}
		for(k=0; k<j; k++)if(g[k])free(g[k]);
		if(f[j]!=0)return 1;
	}
	if(fgets(in,sizeof in,ff))return 1;
	return 0;
}

comment(f,a)
int (*a)();
FILE *f;
{
	fprintf(f,"/*\n");
	(*a)(f,0);
	fprintf(f,"*/\n");
}

main(ac,av)
char *av[];
{
	outfd = stdout;
options:
	if(ac>1&&strcmp(av[1],"-echo")==0) {
		echo=1;
		ac--;
		av++;
		goto options;
	}
	if(ac>1&&strcmp(av[1],"-delay")==0) {
		order=1;
		fprintf(STDOUT,"-delay no longer necessary\n");
		ac--;
		av++;
		goto options;
	}
	if(ac>1&&strcmp(av[1],"-debug")==0) {
		debug=1;
		ac--;
		av++;
		goto options;
	}
	if(ac>1&&strcmp(av[1],"-skipxmom")==0) {
		skipxmom=1;
		ac--;
		av++;
		goto options;
	}
	if(ac>1&&strcmp(av[1],"-skipdet")==0) {
		skipdet=1;
		ac--;
		av++;
		goto options;
	}
	if(ac>1&&strcmp(av[1],"-skipsym")==0) {
		skipsym=1;
		ac--;
		av++;
		goto options;
	}
	if(ac>1&&strcmp(av[1],"-skipmix")==0) {
		skipmix=1;
		ac--;
		av++;
		goto options;
	}
	if(ac>1&&strcmp(av[1],"-skipconstr")==0) {
		skipconstr=1;
		ac--;
		av++;
		goto options;
	}
	if(ac>1&&strcmp(av[1],"-skiplinear")==0) {
		skiplinear=1;
		ac--;
		av++;
		goto options;
	}
	mainac=ac; mainav=av;
	sprintf(CC,"%s -c%s",compiler,cflags);
	prompt=STRDUP("");
	fprintf(STDOUT,"please type 'cd something' to name a local directory for your work\n");
	readinput();
}

botch() { fprintf(STDOUT,"botch()\n"); fflush(STDOUT); abort(); }


renum(s)
char *s;
{
	struct t *t;
	int i,j,k;
	int start,delta;
	parsecmd=0;
	start=delta=10;
	for(k=1; f[k]; k++) {
		t=expr(f[k]);
		if(t==0) {
			fprintf(STDOUT,"can't parse %s in %s\n",f[k],s);
			return;
		}
		delta=evalt(t);
		freet(t);
		if(k==1)start=delta;
	}
	if(k>3) {
		fprintf(STDOUT,"too many fields in %s\n",s);
		return;
	}
	if(start<0||delta<1) {
		fprintf(STDOUT,"nonsense start and delta %s\n",s);
		return;
	}
	for(i=k=0; i<NLINES; i++) {
		if(lines[i]==0)continue;
		lines[k++]=lines[i];
		lines[i]=0;
	}
	if((k-1)*delta+start>=NLINES) {
		fprintf(STDOUT,"line would be out of range %s\n",s);
		return;
	}
	while(--k>=0) {
		lines[k*delta+start]=lines[k];
		if(k!=k*delta+start)lines[k]=0;
	}
}

getfunctions(h)
char *h;
{
	char in[1024];
	FILE *f;
	sprintf(in,"%s/interp.h",h);
	f=fopen(in,"r");
	if(f==0)return 0;
	while(fgets(in,sizeof in,f)) {
		if(strncmp(in,"#define NFUNCTIONS ",19)==0) {
			fclose(f);
			return atoi(in+19);
		}
	}
	fclose(f);
	return 0;
}

getdiscrete(h)
char *h;
{
	char in[1024];
	FILE *f;
	sprintf(in,"%s/interp.h",h);
	f=fopen(in,"r");
	if(f==0)return 0;
	while(fgets(in,sizeof in,f)) {
		if(strncmp(in,"#define ANYDISCRETE ",20)==0) {
			fclose(f);
			return atoi(in+20);
		}
	}
	fclose(f);
	return 0;
}
getdinc(h)
char *h;
{
	FILE *f;
	char in[1024];
	sprintf(in,"%s/interp.h",h);
	if(f=fopen(in,"r")) {
		while(fgets(in,sizeof in,f)) {
			if(strncmp(in,"#define DINC ",13)==0) {
				fclose(f);
				return atoi(in+13);
			}
		}
		fclose(f);
	}
	return 0;
}

getnconstr(h)
char *h;
{
	FILE *f;
	char in[1024];
	sprintf(in,"%s/interp.h",h);
	if(f=fopen(in,"r")) {
		while(fgets(in,sizeof in,f)) {
			if(strncmp(in,"#define NCONSTR ",16)==0) {
				fclose(f);
				return atoi(in+16);
			}
		}
		fclose(f);
	}
	return 0;
}

getcontinuous(h)
char *h;
{
	FILE *f;
	char in[1024];
	sprintf(in,"%s/interp.h",h);
	if(f=fopen(in,"r")) {
		while(fgets(in,sizeof in,f)) {
			if(strncmp(in,"#define CONTINUOUS ",19)==0) {
				fclose(f);
				return atoi(in+19);
			}
		}
		fclose(f);
	}
	return 0;
}

getprod(h)
char *h;
{
	FILE *f;
	char in[1024];
	sprintf(in,"%s/interp.h",h);
	if(f=fopen(in,"r")) {
		while(fgets(in,sizeof in,f)) {
			if(strncmp(in,"#define PRODUCT ",16)==0) {
				fclose(f);
				return atoi(in+16);
			}
		}
		fclose(f);
	}
	return 0;
}

char *getprog(h,startflag)
char *h;
{
	int i,j,k;
	char in[1024];
	int dinc,nfunct,contin,discr,prod;
	*in=0;
	dinc=getdinc(h);
	nfunct=getfunctions(h);
	contin=getcontinuous(h);
	discr=getdiscrete(h);
	prod=getprod(h);
	if(discr==0) {
		return STRDUP(startflag?"V":"r*V");
	}
	if(startflag==0&&prod<=nfunct)strcat(in,"rj*V+");
	strcat(in,startflag?"Vc*xcd3":"rc*Vc*xcd3");
	if((i=nfunct*discr)<250)strcat(in,i<50?"^4":i<100?"^3":"^2");
	if(dinc)strcat(in,"*cn3");
	if(contin)strcat(in,"*V");
	return STRDUP(in);
}

char *newprog(s,o)
char *s,*o;
{
	char *p;
	int i,j,k;
	k=strlen(o);
	for(i=j=0; s[i]; i++)if(s[i]=='_')j+=k+1;
	p=(char*)qmalloc((j+i+1)*sizeof*p);
	for(i=j=0; s[i]; i++) {
		p[j]=s[i];
		if(s[i]=='_') {
			p[j++]='(';
			strcpy(p+j,o);
			j+=k;
			p[j]=')';
		}
		j++;
	}
	p[j]=0;
	free(o);
	return p;
}

#define EU(k) (k<NLINES&&(lines[k]==0||strncmp(lines[k],"start",5)==0))
char *programlog()
{
	char *ctime();
	char *p;
	int i,j,k,m,n;
	FILE *f;
	char in[1024];
	static char tag[TAGLEN+1];
	long tloc;
	*tag=0;
	n=getfunctions(header);
	m=getdiscrete(header)+getcontinuous(header);
	sprintf(in,"%s/program.log",header);
	if(stat(in,&statbuf)) {
		fprintf(STDOUT,"creating %s\n",in);
		i=creat(in,0666);
		if(i>=0)close(i);
	}
	f=fopen(in,"r+w");
	if(f==0) {
		fprintf(STDOUT,"can't write %s\n",in);
		return "aaaa";
	}
	k=j=0;
	while(fgets(in,sizeof in,f)) {
		if(strncmp(in,"p.",2)==0) {
			if(j==0&&k>0) {
				while(EU(k))k++;
				if(k<NLINES)j++;
			}
			if(j==0&&k>0) {
				fclose(f);
				return tag;
			}
			k=j=0;
			for(p=in+2; *p&&*p!='.'; p++);
			if(*p++!='.')continue;
			while(*p&&*p!='.')p++;
			if(*p++!='.')continue;
			for(i=0; i<TAGLEN; i++)if(!islower(p[i]))break;
			if(i<TAGLEN)continue;
			p[i]=0;
			strcpy(tag,p);
		}
		else {
			if(j==0) {
				if(*in)in[strlen(in)-1]=0;
				while(EU(k))k++;
				if(k>=NLINES||STRCMP(in,lines[k++]))j++;
			}
		}
	}
	if(j==0&&k>0) {
		while(EU(k))k++;
		if(k<NLINES)j++;
	}
	if(j==0&&k>0) {
		fclose(f);
		return tag;
	}
	if(*tag)incrtag(tag); else strcpy(tag,"aaaa");
	time(&tloc);
	sprintf(in,"p.%d.%d.%s %s",m,n,tag,ctime(&tloc));
	fprintf(f,"%s",in);
	writeesse2(f);
	fclose(f);
	return tag;
}

incrtag(s)
char *s;
{
	int i;
	if(strlen(s)!=TAGLEN) {
		fprintf(STDOUT,"bad tag: %s\n",s);
		return;
	}
	i=TAGLEN-1;
	while(i>=0) {
		if(s[i]=='z') {
			s[i]='a';
			i--;
		}
		else {
			s[i]++;
			break;
		}
	}
}

char *getprogtag(h,unkn)
char *unkn;
char *h;
{
	char in[1024];
	static char tag[TAGLEN+1];
	char *p;
	int i,j,k;
	FILE *f;
	strcpy(tag,"aaaa");
	sprintf(in,"%s/program.log",h);
	f=fopen(in,"r");
	if(f==0)return tag;
	j=k=0;
	while(fgets(in,sizeof in,f)) {
		if(*in)in[strlen(in)-1]=0;
		if(strncmp(in,"p.",2)==0) {
			if(k>0&&j==0) {
				while(EU(k))k++;
				if(k<NLINES)j++;
			}
			if(k>0&&j==0) {
				fclose(f);
				return tag;
			}
			k=j=0;
			for(p=in+2; *p&&*p!='.'; p++);
			if(*p++!='.')continue;
			while(*p&&*p!='.')p++;
			if(*p++!='.')continue;
			for(i=0; i<TAGLEN; i++)if(!islower(p[i]))break;
			if(i<TAGLEN)continue;
			p[i]=0;
			strcpy(tag,p);
		}
		else if(j==0) {
			while(EU(k))k++;
			if(k>=NLINES||STRCMP(lines[k++],in))j++;
		}
	}
	if(k>0&&j==0) {
		while(EU(k))k++;
		if(k<NLINES)j++;
	}
	if(k>0&&j==0) {
		fclose(f);
		return tag;
	}
	fclose(f);
	if(unkn)return unkn; else return tag;
}

interp(s)
char *s;
{
	char cmd[1024];
	if(arch(s,interp))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/interp -precision %d -fieldmin %d -start %d -use %d -invert %d %s",
		header,
		intrprec,intrfmin,intrstart,intruse,
		intrinvert,
		s);
	SYSTEM(cmd);
}

iv(s)
char *s;
{
	char cmd[1024];
	if(arch(s,iv))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv %s",header,s);
	SYSTEM(cmd);
}

dv(s)
char *s;
{
	char cmd[1024];
	if(arch(s,dv))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv -d %s",header,s);
	SYSTEM(cmd);
}

av(s)
char *s;
{
	char cmd[1024];
	if(arch(s,av))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv -a %s",header,s);
	SYSTEM(cmd);
}

pv(s)
char *s;
{
	char cmd[1024];
	if(arch(s,pv))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv -p %s",header,s);
	SYSTEM(cmd);
}
bv(s)
char *s;
{
	char cmd[1024];
	if(arch(s,bv))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv -b %s",header,s);
	SYSTEM(cmd);
}
cv(s)
char *s;
{
	char cmd[1024];
	if(arch(s,cv))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv -c %s",header,s);
	SYSTEM(cmd);
}

ev(s)
char *s;
{
	char cmd[1024];
	if(arch(s,ev))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv -e %s",header,s);
	SYSTEM(cmd);
}

fv(s)
char *s;
{
	char cmd[1024];
	if(arch(s,fv))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv -f %s",header,s);
	SYSTEM(cmd);
}
jv(s)
char *s;
{
	char cmd[1024];
	if(arch(s,jv))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"-%s/vvv -j %s",header,s);
	SYSTEM(cmd);
}
check(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,check))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=I",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}

dcheck(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,dcheck))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -type D -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=D",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}

nop(s)
char *s;
{
	arch(s,0);
}

arch(s,funct)
char *s;
int (*funct)();
{
	char in[1024],cmd[1024];
	FILE *f;
	if(!isarch(0,s))return 0;
	sprintf(cmd,"ar t %s",s);
	f=sunpopen(cmd);
	if(f==0)return 0;
	while(fgets(in,sizeof in,f)) {
		if(*in)in[strlen(in)-1]=0;
		if(strcmp(in,"////")==0)break;
		if(wrongpoints(header,in))continue;
		sprintf(cmd,"%s/%s",header?header:".",in);
		sprintf(in,"-ar x %s %s",s,cmd);
		SYSTEM(in);
		if(funct==0)continue;
		(*funct)(cmd);
		unlink(cmd);
	}
	pclose(f);
	return 1;
}

FILE *passign(k,x)
{
	FILE *p;
	char in[2048];
	fflush(STDOUT); fflush(stderr);
	if(header)sprintf(in,"(cd %s;",header);
	else *in=0;
	strcat(in,f[k]+1);
	if(f[k][1])strcat(in," ");
	free(f[k]); f[k]=0;
	while(f[++k]) {
		strcat(in,f[k]);
		free(f[k]);
		f[k]=0;
		if(f[k+1])strcat(in," ");
	}
	if(header)strcat(in,")");
	p=x?popen(in,"w"):0;
	if(p)outfdpipe=1;
	return p;
}

FILE *assign(x)
{
	int k;
	FILE *ff;
	for(k=1; f[k]; k++) {
		if(*f[k]=='>')break;
		if(*f[k]=='|')break;
	}
	if(f[k]==0)return stdout;
	if(f[k+1]==0||f[k][1]) {
		if(f[k][1]==0)return 0;
		if(f[k][0]=='|')return passign(k,x);
		ff=x?hfopen(f[k]+1,"w"):0;
		free(f[k]);
		while(f[k+1]) {
			f[k]=f[k+1];
			k++;
		}
		f[k]=0;
		return ff;
	}
	if(f[k][0]=='|')return passign(k,x);
	ff=x?hfopen(f[k+1],"w"):0;
	free(f[k]); free(f[k+1]);
	while(f[k+2]) {
		f[k]=f[k+2];
		k++;
	}
	f[k]=0;
	f[k+1]=0;
	return ff;
}

unassign()
{
	if(outfd==stdout) {
		if(inprog&&*prompt)fprintf(STDOUT,"%c",*inprog);
		fprintf(STDOUT,"%s",prompt);
		fflush(STDOUT);
		return;
	}
	if(outfdpipe)pclose(outfd); else fclose(outfd);
	outfd=stdout;
	outfdpipe=0;
	if(inprog&&*prompt)fprintf(STDOUT,"%c",*inprog);
	fprintf(STDOUT,"%s",prompt);
	fflush(STDOUT);
}

wrongpoints(h,s)
char *s,*h;
{
	int n,m;
	int i;
	if(h==0)return 0;
f0:
	while(*s&&*s!='.')s++;
	if(*s==0)return 0;
	for(s++,i=0; isdigit(*s); s++)i=i*10+*s-'0';
	if(*s!='.')goto f0;
	if(s[-1]=='.')goto f0;
	m=i;
f1:
	while(*s&&*s!='.')s++;
	if(*s==0) {
		if(m<getfunctions(h))return 1;
		return 0;
	}
	for(s++,i=0; isdigit(*s); s++)i=i*10+*s-'0';
	if(*s!='.')goto f1;
	if(s[-1]=='.')goto f1;
	n=i;
	if(m!=getdiscrete(h)+getcontinuous(h)||n<getfunctions(h))return 1;
	return 0;
}

noheader()
{
	if(header)return 0;
	fprintf(STDOUT,"need a 'cd directory' to get a working directory\n");
	return 1;
}
struct diff {
	struct diff *next;
	char *t;
} lccdummy;

freediff(d)
struct diff *d;
{
	struct diff *e;
	while(e=d) {
		d=d->next;
		free(e->t);
		free(e);
	}
}

diff(s,top)
char *s,*top;
{
	static struct diff *d,*d2;
	struct diff *e;
	if(s==0) {
		freediff(d);
		freediff(d2);
		d=d2=0;
		return;
	}
	if(strncmp(s,top,strlen(top))==0) {
		freediff(d);
		d=d2;
		d2=0;
		fprintf(STDOUT,"%s",s);
		return;
	}
	for(e=d; e; e=e->next) {
		if(STRCMP(s,e->t)==0)break;
	}
	if(e==0)fprintf(STDOUT,"\t%s",s);
	else e->t[0]=0;
	e=(struct diff*)qmalloc(sizeof*e);
	e->t=STRDUP(s);
	e->next=d2;
	d2=e;
}

dkeyword()
{
	fprintf(STDOUT,"\tkeywords: n, runs, extra, time, processors, steps, tiny, program, type\n");
}

isarch(s,t)
char *s,*t;
{
	char in[1024];
	FILE *f;
	*in=0;
	if(t&&*t=='/')s=0;
	if(s==0) {
		if(t==0)return 0;
		strcpy(in,t);
	}
	else if(t==0) {
		strcpy(in,s);
	}
	else {
		strcpy(in,s); strcat(in,"/"); strcat(in,t);
	}
	f=fopen(in,"r");
	if(f==0)return 0;
	if(fgets(in,sizeof in,f)) {
		if(strncmp(in,"!<arch>",7)==0) {
			fclose(f);
			return 1;
		}
	}
	fclose(f);
	return 0;
}

int *getpoints(s)
char *s;
{
	int i,j,k;
	static int number[2];
	char *p,*q;
	int lines;
	FILE *f;
	char in[1024];
	lines=0;
	f=fopen(s,"r");
	if(f) {
		for(lines=0; fgets(in,sizeof in,f); lines++);
		fclose(f);
	}
	number[0]=number[1]=0;
	for(k=0; k<2; k++) {
loop:
		while(*s&&*s!='.')s++;
		if(*s==0)break;
		for(p= ++s; isdigit(*p); p++);
		if(p==s)goto loop;
		number[k]=atoi(s);
		s=p;
		if(*p!='.')goto loop;
	}
	if(k==1) {
		number[1]=number[0];
		number[0]=lines/number[1];
		return number;
	}
	if(k==2)return number;
	number[0]=getdiscrete(header)+getcontinuous(header);
	if(number[0]==0)number[0]=1;
	while(lines%number[0])number[0]++;
	number[1]=lines/number[0];
	return number;
}

listmember(s)
char *s;
{
	int i,j,k;
	FILE *f;
	char in[1024];
	int *num;
	if(s==0) {
		if(*memberar=='/')
		sprintf(in,"ar x %s %s/%s",memberar,header,memberfi);
		else
		sprintf(in,"ar x %s/%s %s/%s",header,memberar,header,memberfi);
		SYSTEM(in);
		sprintf(in,"%s/%s",header,memberfi);
	}
	else {
		if(*s=='/')sprintf(in,"%s",s);
		else sprintf(in,"%s/%s",header,s);
	}
	num=getpoints(in);
	f=fopen(in,"r");
	if(f==0) {
		fprintf(STDOUT,"can't read %s\n",in);
		return 0;
	}
	for(i=0; i<*num; i++)fprintf(STDOUT,"   A(%d)%s  ",i,i<10?" ":"");
	fprintf(STDOUT,"\n");
	for(i=0; i<num[1]; i++) {
		for(j=0; j<*num; j++) {
			if(fgets(in,sizeof in,f)==0)goto xx;
			fprintf(STDOUT,"%10.6f",atof(in));
		}
		fprintf(STDOUT,"\n");
	}
xx:
	if(j<*num) {
		fprintf(STDOUT,"\nshort line!\n");
	}
	fclose(f);
	if(s==0) {
		if(memberfi[0]=='/')sprintf(in,"%s",memberfi);
		else sprintf(in,"%s/%s",header,memberfi);
		unlink(in);
	}
	return 1;
}

tracedesign(s)
char *s;
{
	int i,j,k;
	double ot;
	int nsteps;
	char *h;
	char *alt;
	FILE *f;
	char in[1024];
	char iv[8],*ivt;
	strcpy(iv,"iv");
	ivt=iv;
	if(strncmp(s,"design.",7)==0)k=atoi(s+7);
	else k=atoi(s);
	sprintf(in,"vtrace.%d",k);
	if((f=hfopen(in,"r"))==0) {
		fprintf(STDOUT,"%s/%s not found\n",header,in);
		return 0;
	}
	fprintf(STDOUT,"trace design.%d",k);
	if(k>=nproc||(k<nproc&&design[k]>=0))fprintf(STDOUT,"  finished");
	fprintf(STDOUT,"\n");
	h=0; nsteps=0; ot=0;
	while(fgets(in,sizeof in,f)) {
		if(*in)in[strlen(in)-1]=0;
		if(strncmp(in,"type=",5)==0) {
			if(STRCMP(in+5,"I")==0)strcpy(iv,"iv");
			else if(STRCMP(in+5,"D")==0)strcpy(iv,"d");
			else if(STRCMP(in+5,"A")==0)strcpy(iv,"a");
			else if(STRCMP(in+5,"P")==0)strcpy(iv,"p");
			else if(STRCMP(in+5,"B")==0)strcpy(iv,"b");
			else if(STRCMP(in+5,"C")==0)strcpy(iv,"c");
			else if(STRCMP(in+5,"J")==0)strcpy(iv,"j");
			else if(STRCMP(in+5,"E")==0)strcpy(iv,"e");
			else if(STRCMP(in+5,"F")==0)strcpy(iv,"f");
			continue;
		}
		if(strncmp(in,"h=",2)==0) {
			if(h) {
				fprintf(STDOUT,"\t%5d steps\t%s\t%s=%.12f\n",
					nsteps,h,ivt,ot);
				nsteps=0;
				ivt=iv;
				ot=0;
				free(h);
			}
			h=STRDUP(in+2);
			continue;
		}
		if(strncmp(in,"ot=",3)==0) {
			nsteps++;
			ot=atof(in+3);
			if(in[3]==' ') {
				if(h&&*h=='d')ivt="d";
				else if(h&&*h=='v')ivt="iv";
				else if(h&&*h=='a')ivt="a";
				else if(h&&*h=='p')ivt="p";
				else if(h&&*h=='b')ivt="b";
				else if(h&&*h=='j')ivt="j";
				else if(h&&*h=='e')ivt="e";
				else if(h&&*h=='f')ivt="f";
				else if(h&&*h=='c')ivt="c";
				else ivt=iv;
			}
			else ivt=iv;
			continue;
		}
	}
	if(h) {
		fprintf(STDOUT,"\t%5d steps\t%s\t%s=%.12f\n",
			nsteps,h,ivt,ot);
		free(h);
	}
	fclose(f);
	return 1;
}

acheck(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,acheck))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -type A -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=A",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}

pcheck(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,pcheck))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -type P -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=P",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}

bcheck(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,bcheck))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -type B -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=B",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}

ccheck(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,ccheck))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -type C -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=C",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}


jcheck(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,jcheck))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -type J -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=J",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}

echeck(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,echeck))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -type E -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=E",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}

fcheck(s)
char *s;
{
	char cmd[1024];
	int i=1;
	FILE *p;
	char *ot=0;
	if(arch(s,fcheck))return;
	if(wrongpoints(header,s))return;
	sprintf(cmd,"%s/vtrace -type F -program check %s 2>&1 1>/dev/null",
		header,s);
	p=popen(cmd,"r");
	if(p==0) {
		fprintf(STDOUT,"can't execute %s\n",cmd);
		return;
	}
	while(fgets(cmd,sizeof cmd,p)) {
		if(strncmp(cmd,"h=check",7)==0||strncmp(cmd,"ot=",3)==0) {
			i=0;
			if(strncmp(cmd,"ot=",3)==0) {
				if(ot)free(ot);
				ot=STRDUP(cmd+3);
			}
			continue;
		}
		else if(strncmp(cmd,"type=F",6)==0)continue;
		else if(strncmp(cmd,"pid=",4)==0)continue;
		fprintf(STDOUT,"BAD %s %s",s,cmd);
		goto xx;
	}
	if(i==0)fprintf(STDOUT,"%s %s",s,ot);
xx:
	if(ot)free(ot);
	fflush(STDOUT);
	pclose(p);
}

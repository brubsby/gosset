#include <stdio.h>
#include <unistd.h>
#include "./math.h"
#include <ctype.h>
#include <signal.h>
#include <sys/types.h>
#include <sys/stat.h>
#include "./version.h"
#ifndef GOSSETSRC
#define GOSSETSRC ""
#endif
#ifndef CODELIB
#define CODELIB GOSSETSRC
#endif

typedef char VOID;

#include "./Mmaindef.h"

FILE *assign(),*comfile(),*hfopen(),*passign(),*popen(),*writefile();
VOID *qmalloc();
char *Afunct(),*Dfunct(),*END(),*STRDUP(),*cat(),*dtag(),*examdesign(),
	*getprog(),*myfgets(),*prime(),*programlog(),*quoted(),*unprime();
double atof(),varval(),evalt(),getvvv();
int *getpoints();
struct lin *linform(),*getlin();
struct set *addset(),*constset(),*dupset(),*emptyset(),*evalset(),
	*getset(),*mulset(),*subset();
struct symtab *longname(),*lookup(),*newst(),symcopy();
struct t *addop(),*arex(),*arexeq(),*equation(),*equote(),
	*expop(),*expr(),*gett(),*mulop(),*relop(),*simpterm(),
	*term(),*token(),*uminus(),*duptree(),*arguments();

extern char CC[100];
extern char *buf;
extern double cadd[NCONSTR];
extern int cn[NCONSTR];
extern int comperr;
extern char *compiler;
extern char *cflags;
extern int compline;
extern char *ctxt[NCONSTR];
extern char ctype[NCONSTR];
extern int design[NPROC];
extern int desn;
extern int desproc;
extern int desruns;
extern int dessteps;
extern int destime;
extern int discrvar;
extern char *dstart;
extern char *vvvcmd;
extern char *filehead;
extern char *IVtag;
extern char *f[NFIELDS];
extern double *funadd;
extern double *funmul;
extern int grepdelta;
extern char *grepstring[NGREP];
extern int greptime;
extern int hconstr;
extern char *header;
extern FILE *interpfile;
extern char *lines[NLINES+1];
extern int mainac;
extern char **mainav;
extern int moments;
extern int momiter;
extern int momsymmetry;
extern int momtime;
extern int nconstr;
extern int nfunctions;
extern int ngrep;
extern int npr,npri,nprj;
extern int nproc;
extern int nsymtab;
extern int order;
extern int debug;
extern int skipxmom;
extern int skipdet;
extern int skipsym;
extern int skipmix;
extern int skipconstr;
extern int skiplinear;
extern FILE *outfd;
extern char outlines[GREPBUF];
extern char *memberar,*memberfi;
extern int parsecmd;
extern int pass;
extern int primedvar;
extern char *program;
extern char *inprog;
extern struct set *progset;
extern char *slib[NSLIB];
extern int startused;
extern struct stat statbuf;
extern struct momsym momsym;
extern double tiny;
extern int useused;
extern struct xmom *xmom;
extern int nxmom;
extern char *samplecv;
extern int moviecount;
extern int cmatrix;
extern int nfuncts,npf;
extern struct tf *functs;
extern int functok;

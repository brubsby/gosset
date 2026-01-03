
/* cdefines.c */

/* cfunction.c */
#define SUM(z) ((z)->op==ADDOP||(z)->op==MULOP||(z)->op==UMINUS||(z)->op==UPLUS||(z)->op==SUBOP)
#define CVARIABLE 'w'
#define HASHSZ 300
extern struct ctree {
	struct ctree *d[2];
	struct ctree *next;
	char *text;
} *cbase[HASHSZ];
#define INVNUMD (1024)

/* cgeneral.c */

/* compile.c */
#define PASSSPHERE 0
#define PASSRANGE 0
#define PASSDEFINE 0
#define PASSDISCRETE 0
#define PASSSAMPLECV 3
#define PASSCONSTR 1
#define PASSSET 2
#define PASSMODEL 3
#define PASSFUNCT 1
#define NPASS 10
#define NFIELDS 1000

/* constr.c */
#define NCONSTR 100
extern struct constr {
	struct symtab *st;
	double mul;
} *constr[NCONSTR];

/* discrete.c */

/* linear.c */
#define LINDEBUG 0
#define NONLIN 1e-15
extern struct lin {
	int nvar;
	double add;
	struct linlist {
		char *val;
		double mul;
	} *v;
} zlin;

/* main.c */
#define STDOUT outfd
#define DUMPST 0
#define DUMPCONSTR 0
#define TAGLEN 4
#define NSLIB 100
extern struct momsym {
	char *odd;
	double *con;
	int ncon;
	struct symtab **st;
} momsym;
extern struct xmom {
	int inconstr; /* moment variable in constraint */
	double add,mul; /* from funmul funadd */
	int n; /* size of power array */
	double *moms;
	struct symtab *st;
} zeroxmom,*xmom;
#define SMALL (1e-10)
#define NZ(x)  ((x)>SMALL||(x)<-SMALL)
#define NSTACK 100
#define NGREP 32
#define GREPBUF 4000
extern struct set {
	int n;
	int *pow;
} zset;
extern struct tf {
	struct t *tf;
} *functs;
#define NLINES 10000
#define LINESIZE 16384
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
#define EU(k) (k<NLINES&&(lines[k]==0||strncmp(lines[k],"start",5)==0))
extern struct diff {
	struct diff *next;
	char *t;
} lccdummy;

/* monitor.c */
#define MONDEBUG 0
#define SIGNAL1 SIGINT
#define SIGNAL2 SIGINT
#define MOMTIME 600
#define MOMITER 4000
#define MOMSYMMETRY 1000
#define TINY 1e-8
#define DESTIME 100000
#define DESEXTRA 0
#define DESSTEPS 10000
#define DESPROC 1
#define DESN 1
#define NPROC 50
#define LOOPDELAY 6
#define NJOB (NPROC*2+1)
extern struct job {
	char *com;
	int id;
	int time;
	int (*funct)();
} job[NJOB];
#define RANDTRY 100

/* parse.c */
#define Void 0
#define DEBUG 0
#define UMINUS '~'
#define UPLUS '&'
#define MULOP '*'
#define ADDOP '+'
#define DIVOP '/'
#define SUBOP '-'
#define EXPOP '^'
#define NUMBER '#'
#define EQ '='
#define LE '<'
#define GE '>'
#define VARIABLE 'v'
#define CALL 'c'
#define ARG 'a'
#define ASSIGN 1
#define SYNONYM 2
extern struct t {
	int op;
	struct t *left,*right;
	char *val;
} zt;

/* procon.c */
#define PRODEBUG 0
extern struct pr {
	char *name,*longname;
	double *wts;
	double val;
} *pr;

/* prograndom.c */
#define GAUSS 6 /* dim or bigger that box-muller faster */
#define AX(i) (symtab[st->sphere[i]-symtab].index%npr)

/* progregrad.c */

/* progrenorm.c */

/* rmcon.c */
#define REMOVE 1
#define RMXDEBUG 0
#define REBLOCK 1

/* set.c */
#define EVALDEBUG 0

/* symtab.c */
#define NSYMTAB 100
#define DISCNUM 1
#define DISCTXT 2
#define RANGE 3
#define SPHERE 4
#define VALUE 5
#define LINFORM 6
#define EXECEQUAL 7
#define SET 8
extern struct discrete {
	double val;
	char *tag;
} zdiscrete;
extern struct symtab {
	char *name,*longname;
	int type;
	int ndiscrete;
	struct discrete *discrete;
	int nsphere;
	struct symtab **sphere;
	int index;
	double mul,add;
	double val;
	double *wts;
	struct set *set;
	int mark;
} symtab[NSYMTAB],zsymtab;

/* use.c */

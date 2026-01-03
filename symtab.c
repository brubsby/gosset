#define NSYMTAB 100
#define DISCNUM 1
#define DISCTXT 2
#define RANGE 3
#define SPHERE 4
#define VALUE 5
#define LINFORM 6
#define EXECEQUAL 7
#define SET 8


struct discrete {
	double val;
	char *tag;
} zdiscrete;

struct symtab {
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
int nsymtab;

struct symtab *lookup(s)
char *s;
{
	int i,j,k;
	for(i=0; i<nsymtab; i++)if(STRCMP(s,symtab[i].name)==0)return symtab+i;
	return 0;
}

struct symtab *longname(s)
char *s;
{
	int i,j,k;
	for(i=0; i<nsymtab; i++)if(STRCMP(s,symtab[i].longname)==0)
		return symtab+i;
	return 0;
}


double varval(s)
char *s;
{
	struct symtab *st;
	st=lookup(s);
	if(st==0)return 0;
	return st->val;
}

STRCMP(a,b)
char *a,*b;
{
	if(a==b)return 0;
	if(a==0)return 1;
	if(b==0)return -1;
	return strcmp(a,b);
}

nodef(s)
char *s;
{
	return lookup(s)==0;
}

struct symtab symcopy(st)
struct symtab *st;
{
	int i,j,k;
	char *s;
	struct symtab u;
	if(st==0)botch();
	u= *st;
	u.name=STRDUP(st->name);
	u.longname=STRDUP(st->longname);
	if(st->ndiscrete) {
		u.discrete=(struct discrete*)qmalloc(st->ndiscrete*sizeof*u.discrete);
		for(i=0; i<st->ndiscrete; i++) {
			u.discrete[i].val=st->discrete[i].val;
			u.discrete[i].tag=STRDUP(st->discrete[i].tag);
		}
	}
	if(st->nsphere) {
		u.sphere=(struct symtab**)qmalloc(st->nsphere*sizeof*u.sphere);
		for(i=0; i<st->nsphere; i++)u.sphere[i]=0;
	}
	if(st->wts) {
		u.wts=0;
	}
	if(st->set) {
		u.set=0;
	}
	return u;
}

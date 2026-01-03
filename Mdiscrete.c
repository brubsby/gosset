#include "./Mheader.h"
char *dtag(s)
char *s;
{
	char *p;
	for(p=s; *p; p++);
	while(--p>s&&(isalpha(*p)||isdigit(*p)));
	if(*p=='=') {
		*p=0;
		return p+1;
	}
	return 0;
}

char *quoted(s)
char *s;
{
	char *p;
	if(*s!='"')return 0;
	for(p=s; *p; p++);
	if(--p>s&&*p=='"') {
		*p=0; return s+1;
	}
	return 0;
}

dsort(a,b)
struct discrete *a,*b;
{
	if(a->val<b->val)return -1;
	if(a->val>b->val)return 1;
	return 0;
}

cdiscrete()
{
	struct discrete d[NFIELDS],*dp;
	int i,j,k;
	struct symtab u,*st;
	int ival=0,iquote=0,nval=0;
	int sharpval=0;
	double max,min;
	struct t *t;
	struct lin *a;
	char *p,*s;
	int ipass;
	if(pass!=PASSDISCRETE)return Void;
	for(i=0; i<NFIELDS; i++)d[i]=zdiscrete;
	parsecmd=ASSIGN|SYNONYM;
	for(ipass=0; ipass<2; ipass++) {
		for(k=1; f[k]; k++) {
			if(STRCMP(f[k],"#values")==0) {
				k++;
				if(ipass>0)continue;
				t=expr(f[k]);
				if(t==0) {
					diagnose("bad #values spec",f[k]);
					goto ret;
				}
				a=linform(t);
				freet(t);
				if(a->nvar>0) {
					diagnose("undefined #values",f[k]);
					freelin(a); goto ret;
				}
				freelin(a);
				sharpval=a->add;
				if(sharpval<2||sharpval>NFIELDS) {
					diagnose("illegal #values",f[k]);
					goto ret;
				}
				if(ival==2) {
					for(i=2; i<sharpval; i++) {
						d[ival++].val=(i-1.)*(d[1].val-d[0].val)/(sharpval-1.)+d[0].val;
					}
				}
				else if(ival) {
					diagnose("#values must follow 0 or 2 values","");
					goto ret;
				}
				else for(i=0; i<sharpval; i++) {
					d[ival++].val=2*i/(sharpval-1.)-1.;
				}
				continue;
			}
			s=STRDUP(f[k]);
			if(p=quoted(s)) {
				if(ipass==0) {
					if(ival) {
						diagnose("mixed values",f[k]);
						free(s);
						goto ret;
					}
					d[iquote++].tag=STRDUP(p);
				}
				free(s);
				continue;
			}
			if(p=dtag(s)) {
				if(ipass==0) {
					buf=s; t=arex();
					if(t==0) {
						diagnose("can't parse",s);
						free(s); goto ret;
					}
					a=linform(t);
					if(a->nvar>0) {
						if(a->nvar==1) {
							free(t); freelin(a);
							goto xx;
						}
						diagnose("undefined var",s);
						freet(t); freelin(a); free(s);
						goto ret;
					}
					if(iquote) {
						diagnose("mixed values",f[k]);
						freet(t); freelin(a); free(s);
						goto ret;
					}
					d[ival].val=a->add;
					d[ival++].tag=STRDUP(p);
					freelin(a); freet(t); free(s);
					continue;
				}
			}
xx:
			free(s);
			t=expr(f[k]);
			if(t==0) {
					diagnose("can't parse",f[k]);
					goto ret;
			}
			a=linform(t);
			free(t);
			if(a->nvar==0) {
				if(ipass==0) {
					if(iquote) {
						diagnose("mixed values",f[k]);
						freelin(a); goto ret;
					}
					d[ival++].val=a->add;
				}
			}
			else if(ipass==1) {
				nval=iquote+ival;
				if(sharpval&&(ival!=sharpval||iquote)) {
					diagnose("mixed value spec.","");
					freelin(a);
					goto ret;
				}
				if(nval==1) {
					diagnose("need >=2 values","");
					freelin(a); goto ret;
				}
				if(nval==0) {
					d[ival++].val= -1;
					d[ival++].val=1;
					nval=2;
				}
				if(a->nvar>1) {
					diagnose("extra variables",f[k]);
					freelin(a); goto ret;
				}
				if(a->v[0].mul==0) {
					diagnose("div by zero",f[k]);
					freelin(a); goto ret;
				}
				if((a->add!=0||a->v[0].mul!=1)&&iquote) {
					diagnose("extraneous scaling",f[k]);
					freelin(a); goto ret;
				}
				u=zsymtab;
				u.name=STRDUP(a->v[0].val);
				u.type=ival?DISCNUM:DISCTXT;
				u.mul=1; u.add=0;
				if(ival) {
					min=max=d[0].val;
					for(i=1; i<ival; i++) {
						if(d[i].val<min)min=d[i].val;
						if(d[i].val>max)max=d[i].val;
					}
					if(max<=min) {
						diagnose("max equals min","");
						free(u.name); freelin(a);
						goto ret;
					}
					qsort(d,ival,sizeof*d,dsort);
					for(i=1; i<nval; i++) {
						if(d[i].val==d[i-1].val) {
						diagnose("duplicate vals","");
						freelin(a);
						free(u.name);
						goto ret;
						}
					}
					u.mul=.5*(max-min);
					u.add=.5*(max+min);
					u.add=(u.add-a->add)/a->v[0].mul;
					u.mul/=a->v[0].mul;
				}
				u.ndiscrete=nval;
				u.discrete=(struct discrete*)
					qmalloc(nval*sizeof*u.discrete);
				for(i=0; i<nval; i++) {
					u.discrete[i].val=d[i].val;
					u.discrete[i].tag=STRDUP(d[i].tag);
				}
				for(i=0; i<nval; i++) {
					if(ival)u.discrete[i].val=(d[i].val-min)*2./(max-min)-1;
					else u.discrete[i].val=(2.*i)/(nval-1)-1;
				}
				st=lookup(u.name);
				if(st) {
					if(st->type==EXECEQUAL) {
						u.longname=STRDUP(st->longname);
						clearst(st);
						st=0;
					}
				}
				j=0;
				if(st) {
					if(STRCMP(u.longname,st->longname)
					||u.type!=st->type
					||u.ndiscrete!=st->ndiscrete)j=1;
					else for(i=0; i<nval; i++) {
						if(STRCMP(u.discrete[i].tag,
							st->discrete[i].tag))
							j++;
						if(u.discrete[i].val!=
							st->discrete[i].val)
							j++;
					}
					if(j) {
						diagnose("dupl. defn",f[k]);
						st=newst();
						*st=u;
						clearst(st);
						freelin(a);
						goto ret;
					}
					st=newst(); *st=u; clearst(st);
					freelin(a); continue;
				}
				{struct symtab *craybug; craybug=newst(); *craybug=u; }
				freelin(a);
			}
		}
	}
ret:
	for(i=0; i<NFIELDS; i++) {
		if(d[i].tag)free(d[i].tag);
	}
}

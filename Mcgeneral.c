#include "./Mheader.h"
cgeneral()
{
	int i,j,k;
	double d,e,temp;
	struct symtab *st;
	struct t *t,*tt;
	struct constr *c;
	struct lin *a;
	int ipass;
	int op;
	if(pass!=PASSCONSTR)return Void;
	parsecmd=ASSIGN;
	for(ipass=0; ipass<2; ipass++) {
		for(k=1; f[k]; k++) {
			t=expr(f[k]);
			if(t==0) {
				diagnose("bad expression",f[k]);
				return Void;
			}
			if(ipass==0) {
				freet(t); continue;
			}
			if((op=t->op)!=LE&&op!=EQ&&op!=GE) {
				freet(t); continue;
			}
			if(op==LE) {
				tt=t->left; t->left=t->right; t->right=tt;
			}
			t->op=SUBOP;
			a=linform(t);
			freet(t);
			if(a->nvar<1) {
				if(a->nvar>0)
				 diagnose("need >=1 variables in constraint",
					f[k]);
				freelin(a); continue;
			}
			if(op==EQ) {
				for(i=0; i<a->nvar; i++) {
					if(primed(a->v[i].val)) {
						a->v[i].val=unprime(a->v[i].val);
					}
				}
			}
			else {
				j=0;
				for(i=0; i<a->nvar; i++) {
					if(primed(a->v[i].val))j++;
				}
				if(j>0&&j<a->nvar)for(i=0; i<a->nvar; i++) {
					if(!primed(a->v[i].val))
						a->v[i].val=prime(a->v[i].val);
				}
			}

			j=0;
			temp=a->add;
eqloop:

			a->add=temp;
			c=(struct constr*)qmalloc(a->nvar*sizeof*c);
			for(i=0; i<a->nvar; i++) {
				c[i].st=lookup(a->v[i].val);
				if(c[i].st==0) {
					diagnose("undefined",a->v[i].val);
					free(c); freelin(a); return Void;
				}
				a->add+=a->v[i].mul*c[i].st->add;
				c[i].mul=a->v[i].mul*c[i].st->mul;
			}
			ctype[nconstr]=op;
			cn[nconstr]=a->nvar;
			cadd[nconstr]=a->add;
			if(op==EQ) {
				ctxt[nconstr]=(char*)qmalloc(strlen(f[k])+9);
				sprintf(ctxt[nconstr],"half_of %s",f[k]);
			}
			else ctxt[nconstr]=STRDUP(f[k]);

			/* rescale max abs value = 1 */
			d=1e-35;
			for(i=0; i<a->nvar; i++) {
				e=c[i].mul;
				if(e<0)e= -e;
				if(e>d)d=e;
			}
			for(i=0; i<a->nvar; i++)c[i].mul/=d;
			cadd[nconstr]/=d;

			constr[nconstr++]=c;
			if(nconstr>=NCONSTR) {
				diagnose("too many constraints",f[k]);
				nconstr--;
				freelin(a); return Void;
			}
			for(i=0; i<cn[nconstr-1]; i++) {
				if(!isvar(c[i].st)) {
					diagnose("bad var in constraint",
						c[i].st->name);
					freelin(a);
					return Void;
				}
			}

			if(op==EQ&&primedvar&&j++==0) {
				for(i=0; i<a->nvar; i++) {
					a->v[i].val=prime(a->v[i].val);
				}
				goto eqloop;
			}

			freelin(a);
		}
	}
}

isvar(st)
struct symtab *st;
{
	if(st->name==0)return 0;
	switch(st->type) {
	case SPHERE:
	case RANGE:
	case DISCTXT:
	case DISCNUM:
		return 1;
	}
	return 0;
}

isset(st)
struct symtab *st;
{
	if(st->name==0)return 0;
	switch(st->type) {
	case SPHERE:
	case RANGE:
	case DISCTXT:
	case DISCNUM:
	case SET:
		return 1;
	}
	return 0;
}

#define NCONSTR 100
struct constr {
	struct symtab *st;
	double mul;
} *constr[NCONSTR];
char ctype[NCONSTR]; char *ctxt[NCONSTR]; int cn[NCONSTR]; double cadd[NCONSTR];
int nconstr;
int hconstr;

dumpconstr()
{
	int i,j,k;
	struct symtab *st;
	if(DUMPCONSTR==0)return;
	for(k=0; k<nconstr; k++) {
		if(constr[k]==0) { fprintf(STDOUT,"%d NULL\n",k); continue; }
		fprintf(STDOUT,"%d type %c add %f\t\"%s\"\n",k,ctype[k],cadd[k],ctxt[k]);
		if(cn[k]<0)fprintf(STDOUT,"removed\n");
		for(i=0; i<cn[k]; i++) {
			st=constr[k][i].st;
			fprintf(STDOUT,"\t%d %10.6f %s\n",i,constr[k][i].mul,st->name);
		}
	}
}

clearconstr()
{
	int i,j,k;
	for(k=0; k<nconstr; k++) {
		if(constr[k]==0)continue;
		free(constr[k]);
		ctype[k]=0; cadd[k]=0; cn[k]=0;
		if(ctxt[k])free(ctxt[k]);
		ctxt[k]=0;
	}
	nconstr=0;
}

primed(s)
char *s;
{
	if(s==0)return 0;
	if(*s++==0)return 0;
	while(*s++);
	if(s[-2]=='\'')return 1;
	return 0;
}

char *prime(s)
char *s;
{
	char *p;
	if(s==0)return 0;
	if(primed(s))return s;
	p=(char*)qmalloc(strlen(s)+2);
	strcpy(p,s); strcat(p,"'");
	free(s);
	return p;
}

char *unprime(s)
char *s;
{
	if(!primed(s))return s;
	s[strlen(s)-1]=0;
	return s;
}

int primedvar;

precon()
{
	int i,j,k,l;
	char *s;
	int ny;
	struct symtab u,*st;
	ny=nsymtab;
	for(k=primedvar=0; k<ny; k++) {
		symtab[k].mark=0;
		if(!isvar(symtab+k))continue;
		if(primed(symtab[k].name)) {
			primedvar++;
			s=unprime(STRDUP(symtab[k].name));
			if((st=lookup(s))==0) {
				u=symcopy(symtab+k);
				free(u.name);
				u.name=s;
				u.mark=1;
				{struct symtab *craybug; craybug=newst(); *craybug=u; }
			}
			else {
				free(s);
			}
		}
	}
	if(primedvar==0)return;
	ny=nsymtab;
	for(k=0; k<ny; k++) {
		if(!isvar(symtab+k))continue;
		if(!primed(symtab[k].name)) {
			s=prime(STRDUP(symtab[k].name));
			if(lookup(s)==0) {
				u=symcopy(symtab+k);
				free(u.name);
				u.name=s;
				u.mark=1;
				{struct symtab *craybug; craybug=newst(); *craybug=u; }
			}
			else free(s);
		}
	}
	for(k=0; k<nsymtab; k++) {
		if(symtab[k].mark==0||symtab[k].nsphere==0)continue;
		s=STRDUP(symtab[k].name);
		if(primed(s))s=unprime(s);
		else s=prime(s);
		st=lookup(s);
		if(st==0)botch();
		free(s);
		if(st->nsphere!=symtab[k].nsphere)botch();
		for(i=0; i<symtab[k].nsphere; i++) {
			s=STRDUP(st->sphere[i]->name);
			if(primed(s))s=unprime(s);
			else s=prime(s);
			symtab[k].sphere[i]=lookup(s);
			if(symtab[k].sphere[i]==0)botch();
			free(s);
		}
	}
	for(k=0; k<nsymtab; k++) {
		if(symtab[k].mark==0||symtab[k].nsphere==0)continue;
		for(i=0; i<symtab[k].nsphere; i++) {
			st=symtab[k].sphere[i];
			if(st->type!=SPHERE||st->nsphere!=symtab[k].nsphere)
				goto spherr;
			for(j=0; j<st->nsphere; j++) {
				for(l=0; l<symtab[k].nsphere; l++) {
					if(symtab[k].sphere[l]==st->sphere[j])
						break;
				}
				if(l>=symtab[k].nsphere)goto spherr;
			}
		}
	}
	for(k=0; k<nsymtab; k++) {
		if(symtab[k].type!=SPHERE)continue;
		i=primed(symtab[k].name);
		for(j=0; j<symtab[k].nsphere; j++)
			if(primed(symtab[k].sphere[j]->name)!=i)break;
		if(j<symtab[k].nsphere)goto spherr;
	}
	return;
spherr:
	diagnose("incomplete or inconsistent spec. of primed spheres","");
	return;
}

elim(x)
{
	struct symtab *st;
	char *s;
	if(symtab[x].type!=RANGE)return 0;
	if(primedvar==0)return 1;
	if(primed(symtab[x].name)) {
		s=unprime(STRDUP(symtab[x].name));
		st=lookup(s);
		free(s);
		if(st==0)botch();
		if(st->type!=RANGE)return 0;
		return 1;
	}
	s=prime(STRDUP(symtab[x].name));
	st=lookup(s);
	free(s);
	if(st==0)botch();
	if(st->type!=RANGE)return 0;
	return 1;
}

cvsort(a,b)
int *a,*b;
{
	int i,j;
	i=primed(symtab[*a].name);
	j=primed(symtab[*b].name);
	if(!i&&j)return -1;
	if(i&!j)return 1;
	i=symtab[*a].type; if(i==SPHERE)i+=symtab[*a].nsphere;
	j=symtab[*b].type; if(j==SPHERE)j+=symtab[*b].nsphere;
	if(i==DISCTXT)i=DISCNUM; if(j==DISCTXT)j=DISCNUM;
	if(i<j)return -1;
	if(i>j)return 1;
	if(i==DISCNUM) {
		i+=symtab[*a].ndiscrete;
		j+=symtab[*b].ndiscrete;
		if(i<j)return -1;
		if(i>j)return 1;
	}
	return STRCMP(symtab[*a].name,symtab[*b].name);
}

consort(a,b)
int *a,*b;
{
	int i,j;
	if(cn[*a]<=0)i=1; else i=0;
	if(cn[*b]<=0)j=1; else j=0;
	if(i<j)return -1;
	if(i>j)return 1;
	i=cn[*a]&&primed(constr[*a][0].st->name);
	j=cn[*b]&&primed(constr[*b][0].st->name);
	if(i>j)return 1;
	if(i<j)return -1;
	return *a-*b;
}

sortconstr()
{
	int i,j,k;
	int c[NCONSTR];
	int xcn[NCONSTR],xctype[NCONSTR];
	struct constr *xconstr[NCONSTR];
	double xcadd[NCONSTR];
	char *xctxt[NCONSTR];
	for(i=0; i<nconstr; i++)c[i]=i;
	qsort(c,nconstr,sizeof*c,consort);
	for(i=0; i<nconstr; i++) {
		xconstr[i]=constr[c[i]];
		xcn[i]=cn[c[i]];
		xcadd[i]=cadd[c[i]];
		xctype[i]=ctype[c[i]];
		xctxt[i]=ctxt[c[i]];
	}
	for(i=0; i<nconstr; i++) {
		constr[i]=xconstr[i];
		cn[i]=xcn[i];
		cadd[i]=xcadd[i];
		ctype[i]=xctype[i];
		ctxt[i]=xctxt[i];
	}
}

momtext()
{
	int i,j,k;
	extern int npr;
	char *s;
	struct symtab *st;
	if(funmul)free(funmul); if(funadd)free(funadd);
	funmul=(double*)qmalloc(npr*sizeof*funmul);
	funadd=(double*)qmalloc(npr*sizeof*funadd);
	for(k=0; k<nsymtab; k++) {
		if(!isvar(symtab+k))continue;
		if(symtab[k].index<0)continue;
		if(primedvar==0) {
			funmul[symtab[k].index]=1;
			funadd[symtab[k].index]=0;
		}
		else if(primed(symtab[k].name))continue;
		else {
			s=prime(STRDUP(symtab[k].name));
			st=lookup(s);
			free(s);
			if(st==0)botch();
			funmul[symtab[k].index]=st->mul/symtab[k].mul;
			funadd[symtab[k].index]=(st->add-symtab[k].add)/
				symtab[k].mul;
		}
	}
}

halfset()
{
	int i,j,k;
	extern int npr;
	extern int npf;
	int nnpf;
	if(primedvar==0)return;
	nnpf=npf-npr/2;
	if(npr%2)botch();
	for(k=0; k<nsymtab; k++) {
		if(symtab[k].set==0)continue;
		for(j=0; j<symtab[k].set->n; j++) {
			for(i=0; i<npr/2; i++) {
				symtab[k].set->pow[j*nnpf+i]=
				symtab[k].set->pow[j*npf+i]+
				symtab[k].set->pow[j*npf+i+npr/2];
			}
			while(i<nnpf)symtab[k].set->pow[j*nnpf+i++]=0;
		}
	}
}


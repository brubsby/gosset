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

int comperr;
int compiled;
int changed;
int useused,startused;
int compline;
int pass;
char *f[NFIELDS];

FILE *comfile(s)
char *s;
{
	int list();
	FILE *f;
	f=writefile(s);
	comment(f,list);
	return f;
}

compile()
{
	extern int npri,nprj,npr;
	extern int hpcon,npcon;
	int i,k,l;
	FILE *ff,*ffu;
	int list();
	char *programlog();
	char essefile[100];
	char essefile2[100];
	char essefile3[100];
	compiled=0;
	if(samplecv)free(samplecv);
	samplecv=0;
	if(functs)free(functs);
	functs=0;
	nfuncts=0;
	if(!okcompile()) {
		return 0;
	}
	comperr=0;
	useused=0;
	startused=0;
	if(interpfile)fclose(interpfile);
	interpfile=writefile(cat(header,"/interp.h"));
	comment(interpfile,list);
	for(k=0; k<nsymtab; k++)clearst(&symtab[k]);
	nsymtab=0;
	clearconstr();
	clearfunct();
	for(pass=0; pass<=NPASS; pass++) {
		if(comperr)goto compquit;
		if(pass==PASSCONSTR) {
			compline=NLINES;
			precon();
			if(comperr)goto compquit;
		}
		if(pass==PASSSET) {
			dumpst();
			dumpconstr();
			compline=NLINES;
			procon();
			if(comperr)goto compquit;
			rmcon();
			rmconx();
			dumpconstr();
			npf=npr+nfuncts;
			gensets();
			momtext();
			progconstr(ff=comfile(cat(header,"/constraint.h")));fclose(ff);
			i=discrvar; discrvar=1;
			progconstr(ff=comfile(cat(header,"/uconstraint.h")));fclose(ff);
			discrvar=i;
			hconstr=nconstr;
			hpcon=npcon;
			if(primedvar) {
				halfset();
				npcon=halfpcon();
				halfpr();
				nconstr=halfconstr();
				npr/=2; npri/=2; nprj=npr+1;
				npf=npr+nfuncts;
			}
		}
		for(l=0; l<NLINES; l++) {
			if(lines[l]==0)continue;
			compline=l;
			breakout(lines[l]);
			if(STRCMP(f[0],"sphere")==0)csphere();
			else if(STRCMP(f[0],"range")==0)crange();
			else if(STRCMP(f[0],"misc")==0)crange();
			else if(STRCMP(f[0],"discrete")==0)cdiscrete();
			else if(STRCMP(f[0],"model")==0)cfunction();
			else if(STRCMP(f[0],"constraint")==0)cgeneral();
			else if(STRCMP(f[0],"set")==0)cset();
			else if(STRCMP(f[0],"use")==0)cuse();
			else if(STRCMP(f[0],"start")==0)cstart();
			else if(STRCMP(f[0],"comment")==0)ccomment();
			else if(STRCMP(f[0],"samplecv")==0)csamplecv(lines[l]);
			else if(STRCMP(f[0],"cmatrix")==0)csamplecv(lines[l]);
			else if(STRCMP(f[0],"code")==0)csamplecv(lines[l]);
			else cdefines();
		}
	}
	compline=NLINES;
	dumppr(interpfile,0);
	dumptag(interpfile);
	dumpsphere(interpfile);
	progsamplecv(ff=comfile(cat(header,"/samplecv.h")));fclose(ff);
	progfunct(ffu=comfile(cat(header,"/define.h")));
	progrenorm(ff=comfile(cat(header,"/renorm.h")));fclose(ff);
	progregrad(ff=comfile(cat(header,"/regrad.h")));fclose(ff);
	prograndom(ff=comfile(cat(header,"/random.h")));fclose(ff);
	i=discrvar; discrvar=1;
	k=skipxmom; skipxmom=1;
	progfunct(ff=comfile(cat(header,"/udefine.h")));fclose(ff);
	skipxmom=k;
	progrenorm(ff=comfile(cat(header,"/urenorm.h")));fclose(ff);
	progregrad(ff=comfile(cat(header,"/uregrad.h")));fclose(ff);
	prograndom(ff=comfile(cat(header,"/urandom.h")));fclose(ff);
	discrvar=i;
	dumpst();
	dumpnfunct(interpfile);
	printpr(STDOUT);
	printcon(STDOUT,0);
	if(primedvar) {
		fprintf(STDOUT,"\nprimed variables:\n");
		printppr(STDOUT);
		printpcon(STDOUT,0);
	}
	fprintf(interpfile,"/*\n"); printcon(interpfile,0);
		if(primedvar)printpcon(interpfile,0);
		fprintf(interpfile,"*/\n");
	progprcon(interpfile);
	dumpdiscr(interpfile);
	dumpcondiscr(interpfile);
	fclose(interpfile);
	interpfile=0;
	printfunct(STDOUT);
	if(samplecv&&cc("samplecvtest")==0)comperr++;
	if(comperr) {
		fclose(ffu);
		return 0;
	}
	symmetry(ffu); fclose(ffu);
	compiled=1;
	sprintf(essefile,"%s/esse.program",header);
	changed=1;
	if(ff=fopen(essefile,"r")) {
		if(cmpesse(ff)==0)changed=0;
		fclose(ff);
	}
	if(changed) {
		ff=fopen(essefile,"w");
		writeesse(ff);
		fclose(ff);
	}
	sprintf(essefile2,"%s/esse.program2",header);
	changed=1;
	if(ff=fopen(essefile2,"r")) {
		if(cmpesse2(ff)==0)changed=0;
		fclose(ff);
	}
	if(changed) {
		ff=fopen(essefile2,"w");
		writeesse2(ff);
		fclose(ff);
		fprintf(STDOUT,"\nprogram tag is %s\n",programlog());
	}
	sprintf(essefile3,"%s/esse.program3",header);
	changed=1;
	if(ff=fopen(essefile3,"r")) {
		if(cmpesse3(ff)==0)changed=0;
		fclose(ff);
	}
	if(changed) {
		ff=fopen(essefile3,"w");
		writeesse3(ff);
		fclose(ff);
	}
	return 1;
compquit:
	if(interpfile) {
		fclose(interpfile);
		interpfile=0;
	}
	return 0;
}

breakout(s)
char *s;
{
	int i,j,k;
	char *q;
	for(k=0; k<NFIELDS; k++) {
		if(f[k])free(f[k]); f[k]=0;
		while(*s==' '||*s=='\t')s++;
		if(*s==0)break;
		for(q=s; *q&&*q!=' '&&*q!='\t'; q++);
		f[k]=(char*)qmalloc(q-s+1);
		for(i=0; i<q-s; i++)f[k][i]=s[i];
		f[k][i]=0;
		s=q;
	}
}

struct symtab *newst()
{
	struct symtab *st;
	int i;
	for(i=0; i<nsymtab; i++)if(symtab[i].name==0)break;
	if(i<nsymtab)st=symtab+i;
	else st=symtab+nsymtab++;
	if(nsymtab>=NSYMTAB) {
		fprintf(STDOUT,"too many symbols %d\n",nsymtab);
		EXIT(1);
	}
	clearst(st);
	return st;
}

clearst(st)
struct symtab *st;
{
	int i;
	if(st->name)free(st->name);
	if(st->longname)free(st->longname);
	if(st->discrete) {
		for(i=0; i<st->ndiscrete; i++)if(st->discrete[i].tag) {
			free(st->discrete[i].tag);
		}
		free(st->discrete);
	}
	if(st->sphere)free(st->sphere);
	if(st->wts)free(st->wts);
	if(st->set)freeset(st->set);
	*st=zsymtab;
}

diagnose(s1,s2)
char *s1,*s2;
{
	static char *a,*b;
	static int c;
	if(comperr++&&compline==c&&STRCMP(a,s1)==0&&STRCMP(b,s2)==0)return;
	c=compline; if(a)free(a); a=STRDUP(s1); if(b)free(b); b=STRDUP(s2);
	if(compline==NLINES) {
		fprintf(STDOUT,"ERROR\t%s %s\n",s1,s2);
		return;
	}
	fprintf(STDOUT,"%d %s\nERROR\t%s %s\n",compline,lines[compline],s1,s2);
}

dumpst()
{
	int i,j,k;
	extern int nprj;
	if(DUMPST==0)return;
	for(k=0; k<nsymtab; k++) {
		if(symtab[k].name==0)continue;
		fprintf(STDOUT,"%d %s (%s) %d %d %d %d %f %f %f %d\n",
			k,symtab[k].name,symtab[k].longname,
			symtab[k].type,symtab[k].ndiscrete,
			symtab[k].nsphere,symtab[k].index,
			symtab[k].mul,symtab[k].add,symtab[k].val,symtab[k].mark);
		if(symtab[k].type==DISCNUM) {
			for(i=0; i<symtab[k].ndiscrete; i++) {
				fprintf(STDOUT,"\t%d %f\n",i,symtab[k].discrete[i].val);
			}
		}
		if(symtab[k].type==DISCTXT) {
			for(i=0; i<symtab[k].ndiscrete; i++) {
				fprintf(STDOUT,"\t%d %10.6f %s\n",
					i,symtab[k].discrete[i].val,
					symtab[k].discrete[i].tag);
			}
		}
		if(symtab[k].type==SPHERE) {
			for(i=0; i<symtab[k].nsphere; i++)
				fprintf(STDOUT,"\t%d\n",symtab[k].sphere[i]-symtab);
		}
		if(symtab[k].wts) {
			for(i=0; i<nprj; i++)fprintf(STDOUT,"\t%d %10.6f\n",
				i,symtab[k].wts[i]);
		}
		if(symtab[k].set) {
			dumpset(symtab[k].set);
		}
	}
}

crange()
{
	int i,j,k,ipass;
	struct symtab u;
	double low,high;
	int nlow;
	struct t *t;
	struct lin *a;
	struct symtab *st;
	if(pass!=PASSRANGE)return;
	nlow=0; low= -1; high=1;
	parsecmd=ASSIGN|SYNONYM;
	for(ipass=0; ipass<=2; ipass++) {
		for(k=1; f[k]; k++) {
			t=expr(f[k]);
			if(t==0) {
				diagnose("bad expression",f[k]);
				return;
			}
			a=linform(t);
			freet(t);
			if(a->nvar==0) {
				if(ipass!=0) {
					freelin(a);
					continue;
				}
				if(nlow==0)low=a->add;
				else if(nlow==1)high=a->add;
				nlow++;
				freelin(a);
				continue;
			}
			if(a->nvar==1) {
				if(STRCMP(f[0],"misc")==0) {
					freelin(a);
					diagnose("free variable in misc",f[k]);
					return;
				}
				if(ipass!=1) {
					freelin(a);
					continue;
				}
				if(nlow!=0&&nlow!=2) {
					diagnose("bad range","");
					freelin(a); return;
				}
				u=zsymtab;
				u.name=STRDUP(a->v[0].val);
				u.type=RANGE;
				if(a->v[0].mul==0) {
					diagnose("div. by zero",f[k]);
					freelin(a); return;
				}
				u.mul=.5*(high-low)/a->v[0].mul;
				u.add=(high-a->add)/a->v[0].mul-u.mul;
				st=lookup(u.name);
				freelin(a);
				if(st) {
					free(u.name);
					if(st->type==EXECEQUAL) {
						st->type=RANGE;
						st->add=u.add;
						st->mul=u.mul;
					}
					if(st->type!=RANGE||
					st->mul!=u.mul||
					st->add!=u.add) {
						diagnose("dupl. def",st->name);
						return;
					}
					continue;
				}
				{struct symtab *craybug; craybug=newst(); *craybug=u; }
				continue;
			}
			diagnose("extra variables",f[k]);
			freelin(a);
			return;
		}
	}
}
csphere()
{
	int i,j,k,ipass,dim,dim2,cdim,iradius,icenter,dup;
	double center[NFIELDS],radius;
	struct t *t;
	struct lin *a;
	struct symtab *st,u,*vlist[NFIELDS];
	char *s2;
	if(pass!=PASSSPHERE)return;
	parsecmd=ASSIGN|SYNONYM;
	dim=dim2=cdim=0;
	radius=1;
	iradius=icenter=0;
	for(i=0; i<NFIELDS; i++)center[i]=0;
	for(ipass=0; ipass<2; ipass++) {
		for(k=1; f[k]; k++) {
			if(STRCMP(f[k],"radius")==0) {
				t=expr(f[k+1]);
				if(t==0) {
					diagnose("bad radius",f[k]);
					return;
				}
				a=linform(t); freet(t);
				if(a->nvar>0) {
					diagnose("undefined radius",f[k+1]);
					freelin(a); return;
				}
				if(iradius++==0)radius=a->add;
				else if(radius!=a->add) {
					diagnose("dupl. radius",f[k+1]);
					freelin(a);
					return;
				}
				freelin(a);
				if(f[++k]==0)return;
				continue;
			}
			if(STRCMP(f[k],"center")==0) {
				for(j= ++k; f[j]; j++) {
					t=expr(f[j]);
					if(t==0)break;
					a=linform(t);
					freet(t);
					if(a->nvar>0) {
						freelin(a); break;
					}
					if(icenter==0)center[j-k]=a->add,cdim++;
					else if(a->add!=center[j-k]) {
						diagnose("dupl. center",f[j]);
						freelin(a); return;
					}
					freelin(a);
				}
				icenter++;
				k=j-1;
				continue;
			}
			t=expr(f[k]);
			if(t==0) {
				diagnose("bad form",f[k]);
				return;
			}
			a=linform(t); freet(t);
			if(a->nvar!=1) {
				diagnose("too many variables",f[k]);
				freelin(a); return;
			}
			if(ipass<1) {
				dim++;
				freelin(a); continue;
			}
			if(a->v[0].mul==0) {
				diagnose("div by zero",f[k]);
				freelin(a); return;
			}
			if(st=lookup(a->v[0].val)) {
				s2=STRDUP(st->longname);
				if(st->type==EXECEQUAL)clearst(st);
			}
			else s2=0;
			st=newst();
			st->type=SPHERE;
			st->mul=radius/a->v[0].mul;
			st->add=center[dim2]-a->add/a->v[0].mul;
			st->nsphere=dim;
			st->name=STRDUP(a->v[0].val);
			st->longname=s2;
			vlist[dim2++]=st;
			freelin(a);
			continue;
		}
	}
	if(cdim&&cdim!=dim2) {
		diagnose("disparate dimensions","");
		return;
	}
	dup=0;
	for(k=0; k<dim2; k++) {
		st=lookup(vlist[k]->name);
		vlist[k]->sphere=(struct symtab**)qmalloc(dim2*sizeof*vlist[i]->sphere);
		for(i=0; i<dim2; i++)vlist[k]->sphere[i]=lookup(vlist[i]->name);
		if(st==vlist[k])continue;
		dup++;
		if(STRCMP(st->longname,vlist[k]->longname))goto bad;
		if(st->type!=SPHERE)goto bad;
		if(st->mul!=vlist[k]->mul)goto bad;
		if(st->add!=vlist[k]->add)goto bad;
		if(st->nsphere!=vlist[k]->nsphere)goto bad;
		for(i=0; i<dim2; i++) {
			for(j=0; j<dim2; j++) {
				if(st->sphere[j]==vlist[k]->sphere[i])break;
			}
			if(j==dim2) {
bad:
				diagnose("dupl definition","");
				return;
			}
		}
	}
	if(dim2)i=primed(vlist[0]->name);
	for(k=1; k<dim2; k++)if(primed(vlist[i]->name)!=i) {
		diagnose("mixed primed and unprimed variables in sphere","");
		break;
	}
	if(dup) {
		if(dup!=dim2)goto bad;
		for(k=0; k<dim2; k++)clearst(vlist[k]);
	}
}



ccomment()
{
	int i,j;
	for(i=0; f[i]; i++)
		for(j=0; f[i][j]; j++)
			if(j&&f[i][j]=='/'&&f[i][j-1]=='*') {
				diagnose("text '*/' not permitted","");
				return;
			}
}

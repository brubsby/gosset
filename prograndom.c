#define GAUSS 6 /* dim or bigger that box-muller faster */
prograndom(f)
FILE *f;
{
	double maxrange();
	double hi,lo;
	int i,j,k,l,m,n;
	struct symtab *st;
	int disc=0;
	if(useused+startused) {
		fprintf(f,"#if INTEGRATE==0\nswitch(k) {\n");
		proguse(f);
		fprintf(f,"\tdefault:\n");
		fprintf(f,"#endif\n");
	}
	setmixture();
	for(k=0; k<nsymtab; k++) {
		st=symtab+k;
		if(st->index<0)continue;
		if(primedvar) {
			if(st->index>=npr)fprintf(f,"#if MOMENTS==1\n");
			else fprintf(f,"#if MOMENTS==0\n");
		}
		switch(st->type) {
		case RANGE:
rangecase:
			if(mixture(f,st))break;
			hi=maxrange(st->index,1);
			lo=maxrange(st->index,0);
			if(!NZ(hi-lo)) { hi=1; lo= -1; }
			fprintf(f,"\tA(%d)=",st->index%npr);
			i=hi-lo;
			if(NZ(hi-lo-i))fprintf(f,"%.14f",hi-lo);
			else fprintf(f,"%d",i);
			fprintf(f,"*unif()");
			i=lo;
			if(NZ(lo-i)) {
				if(lo<0)fprintf(f,"%.14f",lo);
				else fprintf(f,"+%.14f",lo);
			}
			else {
				if(i) {
					if(i<0)fprintf(f,"%d",i);
					else fprintf(f,"+%d",i);
				}
			}
			fprintf(f,";\n");
			break;
		case SPHERE:
			for(i=0; i<st->nsphere; i++) {
				if(st->sphere[i]-symtab<k)break;
			}
			if(i<st->nsphere)break;
			if(st->nsphere>=GAUSS) {
#define AX(i) (symtab[st->sphere[i]-symtab].index%npr)
				fprintf(f,"{double _r,_dsq,_a;\n");
				for(i=0; i<st->nsphere; i++) {
					if(i%2==0)
						fprintf(f,"_r=sqrt(-log(unif())); _a=%.18f*unif(); A(%d)=sin(_a)*_r;\n",atan(1.)*8,AX(i));
					else fprintf(f,"A(%d)=cos(_a)*_r;\n",AX(i));
					fprintf(f,"_dsq%s=A(%d)*A(%d);\n",i==0?"":"+",AX(i),AX(i));
				}
				fprintf(f,"_r=exp(log(unif())/%d)/sqrt(_dsq);\n",st->nsphere);
				for(i=0; i<st->nsphere; i++) {
					fprintf(f,"A(%d)*=_r;\n",AX(i));
				}
				fprintf(f,"}\n");
				break;
			}
			fprintf(f,"do {\n");
			for(i=0; i<st->nsphere; i++) {
				j=st->sphere[i]-symtab;
				j=symtab[j].index;
				if(j<0)botch();
				fprintf(f,"\tA(%d)=2*unif()-1;\n",j%npr);
			}
			fprintf(f,"} while(");
			for(i=0; i<st->nsphere; i++) {
				j=st->sphere[i]-symtab;
				j=symtab[j].index;
				if(j<0)botch();
				if(i)fprintf(f,"+");
				fprintf(f,"A(%d)*A(%d)",j%npr,j%npr);
			}
			fprintf(f,">1);\n");
			break;
		case DISCTXT:
		case DISCNUM:
			/*momsym.odd check*/
			if(primedvar==0||st->index>=npr) {
				if(!isodd(st))momsym.odd[st->index%npr]=0;
			}
			if(discrunif())goto rangecase;
			fprintf(f,"#if RANDOMD\n");
			fprintf(f,"{ static double _v[]={");
			st=symtab+k;
			for(i=0; i<st->ndiscrete; i++) {
				fprintf(f,"%s%.16e",i?",":"",st->discrete[i].val);
			}
			fprintf(f,"};\n");
			fprintf(f,"\tstatic int _n;\n");
			fprintf(f,"\t_n=(unif())*(sizeof _v/sizeof*_v);\n");
			fprintf(f,"\tA(%d)=_v[_n];\n",st->index%npr);
			fprintf(f,"}\n");
			fprintf(f,"#endif\n");
			if(disc++)break;
			fprintf(f,"#if RANDOMD==0\n");
			fprintf(f,"{\tstatic int _bump;\n");
			countnest(k,f,0,0);
			fprintf(f,"\t_bump=1;\n");
			countnest(k,f,1,0);
			fprintf(f,"}\n");
			fprintf(f,"#endif\n");
		}
		if(primedvar)fprintf(f,"#endif\n");
	}
	if(useused+startused) {
		fprintf(f,"#if INTEGRATE==0\n}\n#endif\n");
	}
}
countnest(x,f,code,depth)
FILE *f;
{
	int i,j,k;
	if(code==0) {
		fprintf(f,"\tstatic double _v%d[]={",depth);
		for(i=0; i<symtab[x].ndiscrete; i++) {
			fprintf(f,"%s%.16e",i?",":"",symtab[x].discrete[i].val);
		}
		fprintf(f,"};\n");
		fprintf(f,"\tstatic int _n%d= -1;\n",depth);
	}
	else {
		fprintf(f,"\tif(_n%d<0)_n%d=(unif())*(sizeof _v%d/sizeof*_v%d);\n",depth,depth,depth,depth);
		fprintf(f,"\tif(_bump) {\n");
		fprintf(f,"\t\t_n%d=(_n%d+1)%%(sizeof _v%d/sizeof*_v%d);\n",depth,depth,depth,depth);
		fprintf(f,"\t\tif(_n%d==0)_bump=1; else _bump=0;\n",depth);
		fprintf(f,"\t}\n");
		fprintf(f,"\tA(%d)=_v%d[_n%d];\n",symtab[x].index%npr,depth,depth);
	}
	for(++x; x<nsymtab; x++) {
		if(symtab[x].type==DISCNUM||symtab[x].type==DISCTXT)break;
	}
	if(x<nsymtab) {
		countnest(x,f,code,depth+1);
	}
}

isoddsort(a,b)
double *a,*b;
{
	if(*a<*b)return -1;
	if(*a>*b)return 1;
	return 0;
}

isodd(st)
struct symtab *st;
{
	double *tab1,*tab2;
	int i;
	tab1=(double*)qmalloc(st->ndiscrete*sizeof*tab1);
	tab2=(double*)qmalloc(st->ndiscrete*sizeof*tab2);
	for(i=0; i<st->ndiscrete; i++) {
		tab1[i]=st->discrete[i].val;
		tab2[i]= -st->discrete[i].val;
	}
	qsort(tab1,st->ndiscrete,sizeof*tab1,isoddsort);
	qsort(tab2,st->ndiscrete,sizeof*tab2,isoddsort);
	for(i=0; i<st->ndiscrete; i++) {
		if(NZ(tab1[i]-tab2[i]))break;
	}
	free(tab1); free(tab2);
	return i==st->ndiscrete;
}

equivar(a,b)
struct symtab *a,*b;
{
	int i,j,k,ia,ib;
	static double *tab1,*tab2;
	static int ntab;
	static int *p,np;
	if(npf>npr||skipsym)return 0;
	switch(a->type) {
		case DISCNUM:
		case DISCTXT:
			if(b->type!=DISCNUM&&b->type!=DISCTXT)return 0;
			if(b->ndiscrete!=a->ndiscrete)return 0;
			if(ntab<a->ndiscrete) {
				if(tab1) {
					free(tab1); free(tab2);
				}
				tab1=(double*)qmalloc(a->ndiscrete*sizeof*tab1);
				tab2=(double*)qmalloc(b->ndiscrete*sizeof*tab2);
				ntab=a->ndiscrete;
			}
			for(i=0; i<a->ndiscrete; i++) {
				tab1[i]=a->discrete[i].val;
				tab2[i]=b->discrete[i].val;
			}
			qsort(tab1,a->ndiscrete,sizeof*tab1,isoddsort);
			qsort(tab2,b->ndiscrete,sizeof*tab2,isoddsort);
			for(i=0; i<a->ndiscrete; i++) {
				if(NZ(tab1[i]-tab2[i]))break;
			}
			if(i<a->ndiscrete)return 0;
			break;
		case SPHERE:
			if(a->type!=b->type)return 0;
			for(i=0; i<a->nsphere; i++) {
				if(a->sphere[i]==b)break;
			}
			if(i==a->nsphere)return 0;
			break;
		case RANGE:
			if(a->type!=b->type)return 0;
			break;
	}
	ia=a->index%npr;
	ib=b->index%npr;
	if(NZ(funadd[ia]-funadd[ib])||NZ(funmul[ia]-funmul[ib]))return 0;
	if(np!=npr) {
		if(p)free(p);
		p=(int*)qmalloc((npr+1)*sizeof*p);
		np=npr;
	}
	for(i=0; i<npr+1; i++)p[i]=i;
	p[ia]=ib; p[ib]=ia;
	for(k=0; k<momsym.ncon; k++) {
		for(j=0; j<momsym.ncon; j++) {
			for(i=0; i<npr+1; i++)
				if(NZ(momsym.con[k*(npr+1)+i]
				     -momsym.con[j*(npr+1)+p[i]]))break;
			if(i==npr+1)goto samecon;
		}
		return 0;
	samecon:
		;
	}
	for(k=0; k<progset->n; k++) {
		if(progset->pow[k*npr+ia]==progset->pow[k*npr+ib])continue;
		for(j=0; j<progset->n; j++) {
			if(progset->pow[k*npr+ia]!=progset->pow[j*npr+ib])
				continue;
			if(progset->pow[j*npr+ia]!=progset->pow[k*npr+ib])
				continue;
			for(i=0; i<npr; i++) {
				if(progset->pow[k*npr+i]!=progset->pow[j*npr+p[i]])break;
			}
			if(i==npr)goto sameset;
		}
		return 0;
	sameset:
		;
	}
	return 1;
}

symmetry(f)
FILE *f;
{
	int i,j,k;
	char *p;
	struct symtab *st;
	for(i=0; i<npr; i++)momsym.st[i]=0;
	for(k=0; k<nsymtab; k++) {
		st=symtab+k;
		if(st->index<0)continue;
		if(primedvar==0||st->index>=npr) {
			momsym.st[st->index%npr]=st;
		}
	}
	for(i=0; i<npr; i++)if(momsym.st[i]==0)botch();
	zeromoments(f);
	cyclemoments(f);
	if(debug) {
		fprintf(STDOUT,"zero odd moments:");
		for(i=0; i<npr; i++)if(momsym.odd[i])
			fprintf(STDOUT," %s",momsym.st[i]->name);
		fprintf(STDOUT,"\n");
		fprintf(STDOUT,"interchangeable: ");
		p=(char*)qmalloc(npr*sizeof*p);
		for(i=0; i<npr; i++)p[i]=0;
		for(i=0; i<npr; i++) {
			if(p[i])continue;
			for(j=i+1; j<npr; j++) {
				if(equivar(momsym.st[i],momsym.st[j])==0)continue;
				if(p[i]==0)fprintf(STDOUT," (%s",momsym.st[i]->name);
				p[i]=1;
				fprintf(STDOUT," %s",momsym.st[j]->name);
				p[j]=1;
			}
			if(p[i])fprintf(STDOUT,")");
		}
		fprintf(STDOUT,"\n");
		free(p);
	}
}

zeromoments(f)
FILE *f;
{
	int i,j,k;
	fprintf(f,"#ifdef SYMMETRY\n");
	fprintf(f,"static char oddzero[MM][MM]={\n");
	for(k=0; k<progset->n; k++) {
		fprintf(f,"\t{");
		for(j=0; j<progset->n; j++) {
			for(i=0; i<npr; i++) {
				if(momsym.odd[i]==0)continue;
				if((progset->pow[k*npr+i]+progset->pow[j*npr+i])%2)break;
			}
			if(j)fprintf(f,",");
			if(npf==npr&&i<npr)fprintf(f,"0"); else fprintf(f,"1");
		}
		fprintf(f,"}");
		if(k<progset->n-1)fprintf(f,",");
		fprintf(f,"\n");
	}
	fprintf(f,"};\n");
	fprintf(f,"#endif\n");
}

cyclemoments(f)
FILE *f;
{
	int i,j,k,l;
	int *set,progn;
	int *s1,*s2,*s3,*s4;
	progn=progset->n;
	set=(int*)qmalloc(npr*sizeof*set);
	s1=(int*)qmalloc(4*progn*sizeof*s1);
	s2=s1+progn;
	s3=s2+progn;
	s4=s3+progn;
	fprintf(f,"#ifdef SYMMETRY\n");
	for(k=0; k<npr; k++)set[k]=k;
	fprintf(f,"struct mperms {\n\tint n;\n\tchar s2[MM],sn[MM];\n} mperms[] = {\n");
	for(k=0; k<npr; k++) {
		if(set[k]<k)continue;
		for(j=k+1; j<npr; j++) {
			if(equivar(momsym.st[k],momsym.st[j]))set[j]=k;
		}
	}
	for(k=0; k<npr; k++) {
		if(set[k]<k)continue;
		i=0;
		for(j=k; j<npr; j++) {
			if(set[j]==k)i++;
		}
		if(i<=1)continue;
		for(j=k+1; j<npr; j++)if(set[j]==k)break;
		if(j==npr)botch();
		swap(k,j,s1); scopy(s2,s1);
		for(l=j++; j<npr; j++) {
			if(set[j]!=k)continue;
			swap(l,j,s3); smul(s4,s2,s3); scopy(s2,s4);
			l=j;
		}
		fprintf(f,"\t{\n\t\t%d,\n",i);
		swapprint(f,s1);
		fprintf(f,",\n");
		swapprint(f,s2);
		fprintf(f,"\n\t},\n");
	}
	fprintf(f,"\t{\n\t\t1,\n");
	swap(0,0,s1);
	swapprint(f,s1);
	fprintf(f,",\n");
	swapprint(f,s1);
	fprintf(f,"\n\t}\n};\n");
	fprintf(f,"#endif\n");
	free(set);
	free(s1);
}

scopy(to,from)
int *to,*from;
{
	int i;
	i=progset->n;
	while(i-->0)*to++= *from++;
}

smul(prod,a,b)
int *prod,*a,*b;
{
	int i,j,k,n;
	int c;
	n=progset->n;
	for(i=0; i<n; i++) {
		prod[i]=b[a[i]];
	}
}

swap(i1,i2,mat)
int *mat;
{
	int i,j,k;
	static int onpr= -1,*p;
	int n;
	if(npr!=onpr) {
		if(p)free(p);
		onpr=npr;
		p=(int*)qmalloc(npr*sizeof*p);
	}
	n=progset->n;
	for(k=0; k<npr; k++) {
		p[k]=k;
	}
	p[i1]=i2; p[i2]=i1;
	for(k=0; k<n; k++) {
		for(j=0; j<n; j++) {
			for(i=0; i<npr; i++) {
				if(progset->pow[k*npr+i]!=progset->pow[j*npr+p[i]])break;
			}
			if(i!=npr)continue;
			mat[k]=j;
			break;
		}
		if(j==n)botch();
	}
}

swapprint(f,s)
FILE *f;
int *s;
{
	int i,j,n;
	n=progset->n;
	fprintf(f,"\t\t{");
	for(i=0; i<n; i++) {
		j=s[i];
		fprintf(f,"%d",j);
		if(i<n-1)fprintf(f,",");
		else fprintf(f,"}");
	}
}

double maxrange(v,pos)
{
	extern int npcon,hpcon;
	extern double *pcon;
	double *max,*min;
	double s,p,sum;
	int i,j,jl,ju,q,change;
	max=(double*)qmalloc(npr*2*sizeof*max);
	min=max+npr;
	for(i=0; i<npr; i++) {
		max[i]=1;
		min[i]= -1;
	}
	if(v>=npr) { jl=npcon; ju=hpcon; }
	else { jl=0; ju=npcon; }
	for(q=0; q<100; q++) {
	if(debug) {fprintf(STDOUT,"lim %d %d\n",v,q); for(i=0; i<npr; i++)fprintf(STDOUT,"%10.6f",max[i]); fprintf(STDOUT,"\n"); for(i=0; i<npr; i++)fprintf(STDOUT,"%10.6f",min[i]); fprintf(STDOUT,"\n"); }
		change=0;
		for(j=jl; j<ju; j++) {
			sum=pcon[j*nprj+npr];
			for(i=0; i<npr; i++) {
				p=pcon[j*nprj+i];
				if(p>=0) {
					sum+=p*max[i];
				}
				else {
					sum+=p*min[i];
				}
			}
			for(i=0; i<npr; i++) {
				p=pcon[j*nprj+i];
				if(!NZ(p))continue;
				if(p>0) {
					s= -(sum-p*max[i])/p;
					if(s>min[i]+SMALL) {
						min[i]=s;
						change++;
					}
				}
				else {
					s= -(sum-p*min[i])/p;
					if(s<max[i]-SMALL) {
						max[i]=s;
						change++;
					}
				}
			}
		}
		if(change==0)break;
	}
	if(pos)p=max[v%npr]; else p=min[v%npr];
	free(max);
	return p;
}

mixture(f,st)
FILE *f;
struct symtab *st;
{
	extern int npcon,hpcon;
	extern double *pcon;
	int i,j,k,l;
	int jl,ju,index;
	double p,cd;
	index=st->index;
	if(st->mark>=0)return st->mark;
	if(index>=npr) { jl=npcon; ju=hpcon; }
	else { jl=0; ju=npcon; }
	index%=npr;
	j= -(st->mark+1);
	k=0; for(i=0; i<npr; i++) {
		p=pcon[j*nprj+i];
		if(!NZ(p))continue;
		if(NZ(p+1)&&NZ(p-1))break;
		k++;
	}
	if(i<npr)botch();
	if(!NZ(pcon[j*nprj+index]))botch();
	cd=2-k-pcon[j*nprj+npr];
	if(!NZ(cd))cd=0;
	if(cd<0)botch();
	for(i=0; i<index; i++)if(NZ(pcon[j*nprj+i]))break;
	if(i<index)botch();
	fprintf(f,"\t{\tdouble _Q[%d]; int dsort();\n",k);
	for(i=l=0; i<npr; i++) {
		if(!NZ(pcon[j*nprj+i]))continue;
		if(cd)fprintf(f,"\t\t_Q[%d]=unif()*%.16f;\n",l++,1-cd/2);
		else fprintf(f,"\t\t_Q[%d]=unif();\n",l++);
	}
	fprintf(f,"\t\tqsort(_Q,%d,sizeof*_Q,dsort);\n",k);
	for(i=l=0; i<npr; i++) {
		if(!NZ(pcon[j*nprj+i]))continue;
		if(NZ(pcon[j*nprj+i]+1)) {
			if(l)fprintf(f,"\t\tA(%d)=1-2*(_Q[%d]-_Q[%d]);\n",
				i,l,l-1);
			else fprintf(f,"\t\tA(%d)=1-2*_Q[0];\n",i);
		}
		else {
			if(l)fprintf(f,"\t\tA(%d)=2*(_Q[%d]-_Q[%d])-1;\n",
				i,l,l-1);
			else fprintf(f,"\t\tA(%d)=2*_Q[0]-1;\n",i);
		}
		l++;
	}
	fprintf(f,"\t}\n");
	return 1;
}

setmixture()
{
	extern int npcon,hpcon;
	extern double *pcon;
	int k;
	for(k=0; k<nsymtab; k++)symtab[k].mark=0;
	if(skipmix)return;
	setmix(0,npcon);
	setmix(npcon,hpcon);
}

struct mix { int k; char *p; };

sortmix(a,b)
struct mix **a,**b;
{
	return b[0]->k-a[0]->k;
}

setmix(jl,ju)
{
	extern int npcon,hpcon;
	extern double *pcon;
	struct symtab *st;
	int i,j,k,l,m,n;
	double p,cd;
	struct mix *mix,**smix;
	if(jl>=ju)return;
	smix=(struct mix**)qmalloc(ju*sizeof*smix);
	mix=(struct mix*)qmalloc(ju*sizeof*mix);
	for(j=jl; j<ju; j++) {
		mix[j].p=(char*)qmalloc(npr*sizeof*mix[j].p);
		smix[j]=mix+j;
		k=0; for(i=0; i<npr; i++) {
			mix[j].p[i]=0;
			p=pcon[j*nprj+i];
			if(!NZ(p))continue;
			if(NZ(p+1)&&NZ(p-1))break;
			mix[j].p[i]=1;
			k++;
		}
		cd=2-k-pcon[j*nprj+npr];
		if(!NZ(cd))cd=0;
		if(cd<0)k=0;
		if(i<npr)k=0;
		if(k==1)k=0;
		for(i=0; k&&i<npr; i++) {
			if(!NZ(pcon[j*nprj+i]))continue;
			m=i; if(jl)m+=npr;
			for(l=0; l<nsymtab; l++)if(symtab[l].index==m)break;
			if(l==nsymtab)botch();
			if(symtab[l].type!=RANGE&&(symtab[l].type!=DISCNUM&&symtab[l].type!=DISCTXT||!discrunif()))k=0;
		}
		mix[j].k=k;
	}
	qsort(smix+jl,ju-jl,sizeof*smix,sortmix);
	for(j=jl; j<ju; j++) {
		if(smix[j]->k==0)continue;
		for(i=0; i<npr; i++)if(smix[j]->p[i]>1)break;
		if(i<npr)continue;
		for(i=k=0; i<npr; i++) {
			if(smix[j]->p[i]!=1)continue;
			m=i; if(jl)m+=npr;
			for(l=0; l<nsymtab; l++)if(symtab[l].index==m)break;
			st=symtab+l;
			if(l==nsymtab)botch();
			if(k++)st->mark=1;
			else st->mark= -(smix[j]-&mix[0])-1;
			for(l=j+1; l<ju; l++)smix[l]->p[i]*=2;
		}
	}
	for(j=jl; j<ju; j++)free(mix[j].p);
	free(mix);
	free(smix);
}

clearfunct()
{
	if(progset)freeset(progset);
	progset=emptyset();
}

cfunction()
{
	int i,j,k;
	struct t *t;
	if(pass==PASSFUNCT)countfunct();
	if(pass!=PASSMODEL)return;
	for(k=1; f[k]; k++) {
		functok=1;
		t=expr(f[k]);
		functok=0;
		if(t==0) {
			diagnose("illegal set",f[k]);
			return;
		}
		progset=addset(progset,evalset(t));
		freet(t);
	}
}

char *Afunct(i)
{
	static char in[100];
	double mul,add;
	mul=funmul[i];
	add=funadd[i];
	if(!NZ(mul-1))mul=1;
	if(!NZ(add))add=0;
	if(mul==1&&add==0)sprintf(in,"A(%d)",i);
	else if(mul!=1&&add==0)sprintf(in,"A(%d)*(%.18e)",i,mul);
	else if(mul==1&&add!=0)sprintf(in,"(A(%d)+(%.18e))",i,add);
	else if(mul!=1&&add!=0)sprintf(in,"(A(%d)*(%.18e)+(%.18e))",
		i,mul,add);
	return in;
}

char *Dfunct(premul,i)
double premul;
{
	double mul,add;
	static char in[100];
	mul=funmul[i]; add=funadd[i];
	if(!NZ(mul-1))mul=1; if(!NZ(add))add=0;
	mul*=premul; add*=premul;
	if(mul==(int)mul)sprintf(in,"%d",(int)mul);
	else sprintf(in,"(%.18e)",mul);
	return in;
}

progfunct(f)
FILE *f;
{
	int i,j,k,l,m,mm,n;
	int IFDEF;
	double sm[NFIELDS],sa[NFIELDS];
	fprintf(f,"#ifndef XMOMENTS\n");
	for(i=0; i<npr; i++) {
		sm[i]=funmul[i];
		sa[i]=funadd[i];
		if(NZ(sa[i]))momsym.odd[i]=0;
		xmom[i].add=funadd[i];
		xmom[i].mul=funmul[i];
	}
	sortset(progset);

	fprintf(f,"#ifndef MM\n#define MM %d\n#endif\n",progset->n);
	for(IFDEF=0; IFDEF<(primedvar?2:1); IFDEF++) {
		if(IFDEF==0) {
			for(i=0; i<npr; i++) {
				funmul[i]=1;
				funadd[i]=0;
			}
			if(primedvar)fprintf(f,"#if MOMENTS==0\n");
		}
		else {
			for(i=0; i<npr; i++) {
				funmul[i]=sm[i];
				funadd[i]=sa[i];
			}
			fprintf(f,"#if MOMENTS==1\n");
		}

	if(npf>npr) {
		char *in,*buf,*in2,*p;
		for(i=k=0; i<npf; i++) {
			if(i<npr)k+=strlen(pr[i].name);
			else k+=strlen(functs[i-npr].tf->left->val)+strlen(functs[i-npr].tf->val);
		}
		k+=npf*10;
		k+=10;
		in=qmalloc(3*k);
		buf=in+k;
		in2=buf+k;
		for(i=0; i<npr; i++)pr[i].val=0;
		for(n=0; n<progset->n; n++) {
			*in=0;
			for(i=0; i<npf; i++) {
				if(progset->pow[n*npf+i]==0)continue;
				if(i<npr)sprintf(buf,"%s",pr[i].name);
				else sprintf(buf,"%s(%s)",functs[i-npr].tf->left->val,functs[i-npr].tf->val);
				if(*in)strcat(in,"*");
				strcat(in,buf);
				if(progset->pow[n*npf+i]>1) {
					sprintf(buf,"^%d",progset->pow[n*npf+i]);
					strcat(in,buf);
				}
			}
			if(*in==0)strcpy(in,"1");
			doccode(f,in);
			for(k=0; k<npr; k++) {
				if(Deriv(k,IFDEF)==0)continue;
				*in=0;
				*in2=0;
				for(i=0; i<npf; i++) {
					if(progset->pow[n*npf+i]==0)continue;
					if(!ddepends(k,i))p=in; else p=in2;
					if(i<npr)sprintf(buf,"%s",pr[i].name);
					else sprintf(buf,"%s(%s)",functs[i-npr].tf->left->val,functs[i-npr].tf->val);
					if(*p)strcat(p,"*");
					strcat(p,buf);
					if(progset->pow[n*npf+i]>1) {
						sprintf(buf,"^%d",progset->pow[n*npf+i]);
						strcat(p,buf);
					}
				}
				if(*in2)dodccode(f,in2,in,k);
			}
		}
		Cfreeall();
		free(in);
	}
	else for(n=0; n<progset->n; n++) {
		for(i=m=0; i<npf; i++)if(progset->pow[n*npf+i])m++;
		if(m==0) {
			fprintf(f,"F0(1.,%d);\n",npr-1);
			continue;
		}
		mm=m;
		fprintf(f,"F1(");
		for(i=0; i<npf; i++) {
			if((j=progset->pow[n*npf+i])==0)continue;
			fprintf(f,"%s",Afunct(i));
			for(k=1; k<j; k++)fprintf(f,"*%s",Afunct(i));
			if(--mm>0)fprintf(f,"*");
		}
		fprintf(f,",%d);\n",npr-1);
		for(i=0; i<npr; i++) {
			if(Deriv(i,IFDEF)==0)continue;
			if((j=progset->pow[n*npf+i])==0)continue;
			if(m==1&&j==1) {
				fprintf(f,"D(%s,%d);\n",Dfunct(1.,i),i);
				continue;
			}
			fprintf(f,"D(");
			mm=m;
			if(j==1)mm--;
			for(l=0; l<npf; l++) {
				if((j=progset->pow[n*npf+l])==0)continue;
				if(l==i&&j==1)continue;
				if(l==i) {
					fprintf(f,"%s*",Dfunct((double)j--,l));
				}
				fprintf(f,"%s",Afunct(l));
				for(k=1; k<j; k++)fprintf(f,"*%s",Afunct(l));
				if(--mm>0)fprintf(f,"*");
			}
			fprintf(f,",%d);\n",i);
		}
	}


		if(primedvar)fprintf(f,"#endif\n");
	}
	fprintf(f,"#endif\n");
	wxmom(f);
}

dumpnfunct(f)
FILE *f;
{
	fprintf(f,"#define NFUNCTIONS %d\n",progset->n);
	nfunctions=progset->n;
}

deriv(v)
{
	int i,j,k;
	for(k=0; k<nsymtab; k++) {
		if(isvar(symtab+k)&&symtab[k].index==v) {
			if(symtab[k].type==SPHERE||symtab[k].type==RANGE) {
				return 1;
			}
			else {
				return discrunif();
			}
		}
	}
	return 0;
}

discrunif()
{
	return discrvar!=0;
}

Deriv(v,primeset)
{
	if(primeset)return deriv(v+npr); else return deriv(v);
}

printfunct(f)
FILE *f;
{
	int i,j,k,l;
	fprintf(f,"\n");
	if(progset==0||progset->n==0) {
		diagnose("no model declared","");
		return;
	}
	fprintf(f,"model on these variables:\n\n");
	sortset(progset);
	for(k=0; k<progset->n; k++) {
		fprintf(f,"\t");
		l=0;
		for(i=0; i<npf; i++)if(progset->pow[k*npf+i]) {
			if(l++)fprintf(f,"*");
			if(i<npr)fprintf(f,"A(%d)",i);
			else fprintf(f,"%s(%s)",
				functs[i-npr].tf->left->val,
				functs[i-npr].tf->val);
			if(progset->pow[k*npf+i]>1)fprintf(f,"^%d",
				progset->pow[k*npf+i]);
		}
		if(l==0)fprintf(f,"1");
		fprintf(f,"\n");
	}
	fprintf(f,"\n");
	if(npr==npf&&detok(2*progset->n)==0) {
		fprintf(STDOUT,"model may be singular, checking ...\n");
		fflush(STDOUT);
		if(detok(2*progset->n*progset->n)==0&&detok(5000)==0) {
			diagnose("model is singular","");
			return;
		}
		fprintf(STDOUT,"model is ok\n");
	}
	fprintf(STDOUT,"%d functions in model\n\n",progset->n);
	if(npr==npf&&invarset(progset)==0) {
		fprintf(STDOUT,"Warning: model is not translation invariant.\n");
	}
}

detok(m)
{
	int i,j,k,l;
	int y;
	double *d,*v,pivot,rat,max,val,*f;
	int r=100;
	int n;
	if(skipdet||npf>npr) {
		return 1;
	}
	n=progset->n;
	d=(double*)qmalloc((n*n+npr+n)*sizeof*d);
	v=d+n*n;
	f=v+npr;
	for(i=0; i<n; i++)for(j=0; j<n; j++)d[i*n+j]=0;
	for(k=0; k<m; k++) {
		for(i=0; i<npr; i++) {
			r=(r*57)%99991; /* period 99990 */
			for(y=0; y<nsymtab; y++) {
				if(symtab[y].index!=i)continue;
				switch(symtab[y].type) {
				case DISCNUM:
				case DISCTXT:
					j=(r>>2)%symtab[y].ndiscrete;
					v[i]=symtab[y].discrete[j].val;
					goto xx;
				case SPHERE:
				case RANGE:
					v[i]=(r>>2)/(99991.*.25);
					goto xx;
				}
			}
			botch();
xx:;
		}
		for(i=0; i<n; i++) {
			val=1;
			for(j=0; j<npr; j++) {
				l=progset->pow[i*npr+j];
				for(y=0; y<l; y++)val*=v[j];
			}
			f[i]=val;
		}
		for(i=0; i<n; i++)for(j=0; j<n; j++)
			d[i*n+j]+=f[i]*f[j];
	}
	for(i=0; i<n; i++) {
		max=0;
		for(j=0; j<n; j++) {
			rat=d[i*n+j];
			if(rat>max)max=rat;
			else if(-rat>max)max= -rat;
		}
		if(max==0)goto defective;
		for(j=0; j<n; j++)d[i*n+j]/=max;
	}
	for(k=0; k<n; k++) {
		max=0; y=0;
		for(i=k; i<n; i++) {
			val=d[i*n+k];
			if(val>max)y=i,max=val;
			else if(-val>max)y=i,max= -val;
		}
		if(max<SMALL)goto defective;
		pivot=d[y*n+k];
		for(i=0; i<n; i++) {
			if(i==y)continue;
			rat=d[i*n+k]/pivot;
			for(j=0; j<n; j++)d[i*n+j]-=d[y*n+j]*rat;
		}
		for(j=0; j<n; j++)d[y*n+j]/=pivot;
		for(j=0; j<n; j++) {
			val=d[k*n+j]; d[k*n+j]=d[y*n+j]; d[y*n+j]=val;
		}
	}
	free(d);
	return 1;
defective:
	free(d);
	return 0;
}

invarset(s)
struct set *s;
{
	int i,j,k;
	struct set *cs=constset();
	for(k=0; k<s->n; k++) {
		for(j=0; j<npr; j++) {
			if(s->pow[k*npr+j]==0)continue;
			copyelement(cs->pow,s->pow+k*npr);
			cs->pow[j]--;
			for(i=0; i<s->n; i++)if(eqset(cs->pow,s->pow+i*npr))break;
			if(i>=s->n) {
				freeset(cs);
				return 0;
			}
		}
	}
	freeset(cs);
	return 1;
}

double bin(),xmm(),sphprod(),xmm2(),sphmul(),sphshift(),sphbin();
wxmom(f)
FILE *f;
{
	int i,j,k,n;
	double d,bad;
	char *use;
	struct symtab *st;
	double *q;
	char in[100];
	int anybad;
	fprintf(f,"#ifdef XMOMENTS\n");
	if(skipxmom||progset->n==0||npf>npr) {
		fprintf(f,"#define BAD -1\n");
		fprintf(f,"#define ANYBAD 1\n");
		fprintf(f,"static double xmom[1][1];\n");
		fprintf(f,"#endif\n");
		return;
	}
	fprintf(STDOUT,"\nlooking for exact moments\n");
	fflush(STDOUT);
	for(k=0; k<nsymtab; k++) {
		st=symtab+k;
		if(isvar(st)&&st->index>=0&&(!primedvar||st->index>=npr))
			xmom[st->index%npr].st=st;
	}
	for(k=0; k<npr; k++) {
		if(!NZ(xmom[k].add))xmom[k].add=0;
		if(!NZ(xmom[k].mul-1))xmom[k].mul=1;
		j=0; for(n=0; n<progset->n; n++)if(progset->pow[n*npr+k]>j)
				j=progset->pow[n*npr+k];
		j*=2;
		xmom[k].moms=(double*)qmalloc((j+1)*sizeof*xmom[k].moms);
		xmom[k].n=j+1;
		st=xmom[k].st; if(!st)botch();
		switch(st->type) {
		case RANGE:
			for(i=0; i<xmom[k].n; i++) {
				if(i&1)xmom[k].moms[i]=0;
				else xmom[k].moms[i]=1/(i+1.);
			}
			break;
		case SPHERE:
			for(i=0; i<xmom[k].n; i++)
				xmom[k].moms[i]=0; /* not used */
			if(xmom[k].inconstr)
				for(i=0; i<st->nsphere; i++)
					for(j=0; j<npr; j++)
						if(xmom[j].st==st->sphere[i])
							xmom[j].inconstr=1;
			break;
		case DISCNUM:
		case DISCTXT:
			for(i=0; i<xmom[k].n; i++)xmom[k].moms[i]=0;
			for(j=0; j<st->ndiscrete; j++) {
				d=1;
				for(i=0; i<xmom[k].n; i++) {
					xmom[k].moms[i]+=d;
					d*=st->discrete[j].val;
				}
			}
			for(i=0; i<xmom[k].n; i++)xmom[k].moms[i]/=j;
			break;
		default:
			botch();
		}
		d=1;
		for(i=0; i<xmom[k].n; i++) {
			xmom[k].moms[i]*=d;
			d*=xmom[k].mul;
		}
		for(j=xmom[k].n-1; j>=0; j--)
			for(i=0; i<j; i++)xmom[k].moms[j]+=bin(i,j,xmom[k].add)*xmom[k].moms[i];
	}
	n=progset->n;
	q=(double*)malloc(n*n*sizeof*q);
	for(i=0; i<n; i++)for(j=i; j<n; j++) {
		q[i*n+j]=xmm2(progset->pow+i*npr,progset->pow+j*npr);
		q[j*n+i]=q[i*n+j];
	}
	k=n*n;
	use=(char*)qmalloc(k*sizeof*use);
	for(i=0; i<k; i++)use[i]=0;
	for(i=0; i<k; i++) {
		if(q[i]<= -1)continue;
		if(q[i]>=k+1)continue;
		j=q[i]+.5; if(j>=k)continue;
		if(j-q[i]>.000001||j-q[i]<-.000001)continue;
		use[j]=1;
	}
	for(i=0; i<k&&use[i]; i++);
	bad=i;
	free(use);
	for(i=0; i<k; i++)if(q[i]>bad-.000001&&q[i]<bad+.000001)botch();
	fprintf(f,"#define BAD %.0f\n",bad);
	fprintf(f,"static double xmom[%d][%d] = {\n",n,n);
	anybad=0;
	for(i=0; i<n; i++) {
		for(j=0; j<n; j++) {
			d=q[i*n+j];
			for(k=0; k<npr; k++) {
				if(progset->pow[i*npr+k]&&xmom[k].inconstr) {
					d=bad;
					anybad++;
				}
				if(progset->pow[j*npr+k]&&xmom[k].inconstr) {
					d=bad;
					anybad++;
				}
			}
			if(!NZ(d))d=0;
			if(d<(1<<30)&&d>-(1<<30)&&d==(int)d)sprintf(in,"%d",(int)d);
			else {
				sprintf(in,"%.18e",d);
			}
			fprintf(f,"%s%s",j?",":"{",in);
		}
		fprintf(f,"%s\n",i==n-1?"}":"},");
	}
	fprintf(f,"};\n");
	fprintf(STDOUT,"%d values missing from exact moments matrix\n",anybad);
	fprintf(f,"#define ANYBAD %d\n",anybad);
	fflush(STDOUT);
	free(q);
	fprintf(f,"#endif\n");
}

double bin(i,j,a)
double a;
{
	double c=1;
	int k;
	for(k=0; k<i; k++)c*=(j-k)/(double)(k+1);
	while(k++<j)c*=a;
	return c;
}

double xmm(p)
int *p;
{
	struct symtab *st;
	int i,j,k;
	static int onpr,*q;
	static double *mul,*add;
	double d;
	if(onpr!=npr) {
		if(q) { free(add); free(mul); free(q); }
		q=(int*)qmalloc(npr*sizeof*q);
		mul=(double*)qmalloc(npr*sizeof*mul);
		add=(double*)qmalloc(npr*sizeof*add);
		onpr=npr;
	}
	d=1;
	for(k=0; k<npr; k++) {
		if(p[k]==0&&xmom[k].st->type!=SPHERE)continue;
		st=xmom[k].st;
		if(st->type==SPHERE) {
			for(i=0; i<st->nsphere; i++) {
				j=st->sphere[i]->index%npr;
				if(j<k)break;
				q[i]=p[j];
				add[i]=xmom[j].add;
				mul[i]=xmom[j].mul;
			}
			if(i<st->nsphere)continue;
			d*=sphshift(q,mul,add,i);
		}
		else d*=xmom[k].moms[p[k]];
	}
	return d;
}

double sphprod(p,k)
int *p;
{
	int i,j;
	double ans;
	int kterm,r;
	for(i=0; i<k; i++)if(p[i]&1)return 0;
	for(i=0; i<k; i++)if(p[i])break;
	if(i==k)return 1;
	kterm=k;
	ans=1;
	for(j=0; j<k; j++) {
		for(r=p[j]/2; r>0; r--) {
			kterm+=2;
			ans*=(2*r-1.)/kterm;
		}
	}
	return ans;
}

double xmm2(p,q)
int *p,*q;
{
	static int onpr,*r;
	int i;
	if(onpr!=npr) {
		if(r)free(r);
		r=(int*)qmalloc(npr*sizeof*r);
		onpr=npr;
	}
	for(i=0; i<npr; i++)r[i]=p[i]+q[i];
	return xmm(r);
}

double sphmul(p,mul,n)
int *p;
double *mul;
{
	int i,j,k;
	double d;
	d=sphprod(p,n);
	for(k=0; k<n; k++)if(mul[k]!=1) {
		for(i=0; i<p[k]; i++)d*=mul[k];
	}
	return d;
}

double sphshift(p,mul,add,n)
int *p;
double *mul,*add;
{
	double sum;
	int k;
	sum=0;
	for(k=0; k<n; k++)if(add[k])break;
	if(k==n)return sphmul(p,mul,n);
	return sphbin(p,mul,add,n,0);
}

double sphbin(p,mul,add,n,x)
int *p;
double *mul,*add;
{
	int i,j,k;
	double d,sum,e;
	int psave;
	double *a,aa[100];
	if(x>=n)return sphprod(p,n);
	if(add[x]==0) {
		d=sphbin(p,mul,add,n,x+1);
		if(mul[x]==1)return d;
		for(i=0; i<p[x]; i++)d*=mul[x];
		return d;
	}
	psave=p[x];
	sum=0;
	if(psave<100-1)a=aa; else a=(double*)qmalloc((psave+1)*sizeof*a);
	d=1; for(i=0; i<=psave; i++) { a[i]=d; d*=add[x]; }
	d=1;
	for(i=0; i<=psave; i++) {
		p[x]=i;
		e=d*sphbin(p,mul,add,n,x+1);
		if(mul[x]!=1)for(j=0; j<i; j++)e*=mul[x];
		sum+=e*a[psave-i];
		d*=(psave-i)/(i+1.);
	}
	if(a!=aa)free(a);
	return sum;
}

dumpxmom()
{
	int i,j,k;
	for(k=0; k<npr; k++) {
		printf("xmom[%d] var %s index %d add %.6f mul %.6f\n",k,xmom[k].st->name,xmom[k].st->index,xmom[k].add,xmom[k].mul);
		printf("\tinconstr=%d\n",xmom[k].inconstr);
		printf("\tn=%d\n",xmom[k].n);
		for(i=0; i<xmom[k].n; i++)printf("\t%d %.18e\n",i,xmom[k].moms[i]);
	}
	printf("\n");
}


#define SUM(z) ((z)->op==ADDOP||(z)->op==MULOP||(z)->op==UMINUS||(z)->op==UPLUS||(z)->op==SUBOP)
#define CVARIABLE 'w'
#define HASHSZ 300
struct ctree {
	struct ctree *d[2];
	struct ctree *next;
	char *text;
} *cbase[HASHSZ];
int incall;

struct ctree *ccode(),*cparens(),*ccatcv(),*ccatvcv(),*getctree(),*cclog();
struct t *expit(),*vartree(),*tmuladd();

struct ctree *ccode(t)
struct t *t;
{
	struct ctree *y,*z;
	int i;
	double d;
	if(t==0)return 0;
	if(t->op==UMINUS) {
		z=ccode(t->left);
		if(SUM(t->left))z=cparens(z);
		return ccatcv("-",z);
	}
	if(t->op==UPLUS)return ccode(t->left);
	if(t->op==MULOP) {
		if(tnumber(t->left,1.0))return cparens(ccode(t->right));
		if(tnumber(t->right,1.0))return cparens(ccode(t->left));
		if(tnumber(t->left,0.0)||tnumber(t->right,0.0)) {
			t=gett();
			t->op=NUMBER;
			t->val=STRDUP("0");
			y=ccode(t);
			freet(t);
			return y;
		}
		y=ccode(t->left);
		z=ccode(t->right);
		if(t->left->op!=MULOP&&SUM(t->left))y=cparens(y);
		if(t->right->op!=MULOP&&SUM(t->right))z=cparens(z);
		return ccatvcv(y,"*",z);
	}
	if(t->op==DIVOP) {
		if(tnumber(t->right,1.0))return cparens(ccode(t->left));
		if(tnumber(t->left,0.0)) {
			t=gett();
			t->op=NUMBER;
			t->val=STRDUP("0");
			y=ccode(t);
			freet(t);
			return y;
		}
		y=ccode(t->left);
		z=ccode(t->right);
		if(SUM(t->left))y=cparens(y);
		z=cparens(z);
		return ccatvcv(y,"/",z);
	}
	if(t->op==ADDOP) {
		if(tnumber(t->right,0.0))return ccode(t->left);
		if(tnumber(t->left,0.0))return ccode(t->right);
		return ccatvcv(ccode(t->left),"+",ccode(t->right));
	}
	if(t->op==SUBOP) {
		if(tnumber(t->right,0.0))return ccode(t->left);
		z=ccode(t->right);
		if(SUM(t->right))z=cparens(z);
		return ccatvcv(ccode(t->left),"-",z);
	}
	if(t->op==EXPOP) {
		struct t *tt;
		if(t->right->op==NUMBER)tt=t->right;
		else if(t->right->op==UMINUS&&t->right->left->op==NUMBER)tt=t->right->left;
		else tt=0;
		if(tt) {
			d=atof(tt->val);
			if(t->right->op==UMINUS)d= -d;
		}
		if(tt&&d==(int)d&&(d==0||d!= -(int)d)) {
			t=expit(t->left,(int)d);
			y=ccode(t);
			if(d==1)y=cparens(y);
			freet(t);
			return y;
		}
		z=ccode(t->right);
		y=ccode(t->left);
		if(SUM(t->right))z=cparens(z);
		return ccatcv("exp",cparens(ccatvcv(z,"*log",cparens(y))));
	}
	if(t->op==VARIABLE) {
		t=vartree(t);
		y=ccode(t);
		if(SUM(t))y=cparens(y);
		freet(t);
		return y;
	}
	if(t->op==CVARIABLE) {
		return ccatcv(t->val,0);
	}
	if(t->op==NUMBER) {
		char *p;
		for(p=t->val; *p; p++)if(*p=='.'||*p=='e'||*p=='E')
				return ccatcv(t->val,0);
		return ccatcv(t->val,ccatcv(".",0));
	}
	if(t->op==CALL) {
		incall++;
		for(i=0; i<npri; i++)if(strcmp(t->left->val,pr[i].name)==0) {
			y=ccode(t->left);
			if(t->right)diagnose("argument given for functionalized variable",t->left->val);
			incall--;
			return y;
		}
		if(t->left->op==NUMBER)y=ccode(t->right);
		else y=ccatcv(t->left->val,cparens(ccode(t->right)));
		incall--;
		return y;
	}
	if(t->op==ARG) {
		return ccatvcv(ccode(t->left),t->right?",":"",ccode(t->right));
	}
	diagnose("illegal operation in model function call","");
	return 0;
}

struct ctree *cparens(v)
struct ctree *v;
{
	struct ctree *cc;
	int i,j;
	if(v)for(i=j=0; v->text[i]; i++) {
		if(v->text[i]=='(')j++;
		else if(v->text[i]==')')j--;
		if(j==0&&v->text[i+1]==0&&i>0)return v;
		else if(j==0)break;
	}
	if(!v)i=0; else i=strlen(v->text);
	cc=getctree();
	cc->text=(char*)qmalloc(i+3);
	strcpy(cc->text,"(");
	if(v)strcat(cc->text,v->text);
	strcat(cc->text,")");
	cc->d[0]=v;
	return cclog(cc);
}

struct ctree *ccatcv(c,v)
char *c;
struct ctree *v;
{
	struct ctree *cc;
	int i;
	if(c==0||*c==0)return v;
	i=0;
	if(v)i=strlen(v->text);
	cc=getctree();
	cc->text=qmalloc(i+strlen(c)+1);
	strcpy(cc->text,c);
	if(v)strcat(cc->text,v->text);
	cc->d[0]=v;
	return cclog(cc);
}

struct ctree *ccatvcv(v1,c,v2)
struct ctree *v1,*v2;
char *c;
{
	int i;
	struct ctree *cc;
	if(v1&&v2&&c&&strcmp(v1->text,v2->text)>0&&(strcmp(c,"*")==0||strcmp(c,"+")==0)) {
		cc=v1; v1=v2; v2=cc;
	}
	i=0;
	if(c)i=strlen(c);
	if(v1)i+=strlen(v1->text);
	if(v2)i+=strlen(v2->text);
	cc=getctree();
	cc->text=(char*)qmalloc(i+1);
	*cc->text=0;
	if(v1)strcat(cc->text,v1->text);
	if(c)strcat(cc->text,c);
	if(v2)strcat(cc->text,v2->text);
	cc->d[0]=v1;
	cc->d[1]=v2;
	return cclog(cc);
}

struct ctree *getctree()
{
	static struct ctree zt;
	struct ctree *cc;
	cc=(struct ctree*)qmalloc(sizeof*cc);
	*cc=zt;
	return cc;
}

struct t *expit(t,i)
struct t *t;
{
	struct t *u,*v,*w;
	unsigned j;
	if(i==0) {
		u=gett();
		u->op=NUMBER;
		u->val=STRDUP("1.0");
		return u;
	}
	if(i<0) {
		u=gett();
		u->op=DIVOP;
		u->left=gett();
		u->left->op=NUMBER;
		u->left->val=STRDUP("1.0");
		u->right=expit(t,-i);
		return u;
	}
	u=duptree(t);
	w=0;
	for(j=0; i; j++) {
		if((1<<j)&i) {
			i&=~1<<j;
			if(w==0)w=i?duptree(u):u;
			else {
				v=gett();
				v->op=MULOP;
				if(i)v->left=duptree(u);
				else v->left=u;
				v->right=w;
				w=v;
			}
			if(i==0)break;
		}
		v=gett();
		v->op=MULOP;
		v->left=duptree(u);
		v->right=u;
		u=v;
	}
	return w;
}

tnumber(t,val)
struct t *t;
double val;
{
	double d,sign;
	if(t->op==UMINUS&&t->left->op==NUMBER) {
		sign= -1;
		t=t->left;
	} else sign=1;
	if(t->op!=NUMBER)return 0;
	d=sign*atof(t->val);
	if(NZ(d-val))return 0;
	return 1;
}

struct t *vartree(t)
struct t *t;
{
	int i,j,k;
	char in[100];
	struct t *q,*r;
	for(i=0; i<npri; i++)if(strcmp(t->val,pr[i].name)==0)break;
	if(i==npri) {
		diagnose("undefined variable in model",t->val);
		return expr("0");
	}
	if(incall==0) {
		sprintf(in,"A(%d)",i);
		t=gett();
		t->op=CVARIABLE;
		t->val=STRDUP(in);
		return tmuladd(t,funmul[i],funadd[i]+pr[i].val*funmul[i]);
	}
	t=0;
	for(j=0; j<npr; j++) {
		if(pr[i].wts[j]==0)continue;
		sprintf(in,"A(%d)",j);
		q=gett();
		q->op=CVARIABLE;
		q->val=STRDUP(in);
		q=tmuladd(q,funmul[j],funadd[j]+pr[j].val*funmul[j]);
		q=tmuladd(q,pr[i].wts[j],0.0);
		if(t) {
			r=gett();
			r->op=ADDOP;
			r->left=t;
			r->right=q;
			t=r;
		}
		else t=q;
	}
	if(t==0) {
		diagnose("botch in vartree","");
		EXIT(1);
	}
	return tmuladd(t,1.0,pr[i].wts[npr]);
}

struct t *tmuladd(t,m,a)
struct t *t;
double m,a;
{
	struct t *r,*q;
	char in[100];
	if(NZ(m-1.)) {
		q=gett();
		q->op=NUMBER;
		wfloat(in,m);
		q->val=STRDUP(in);
		r=gett();
		r->op=MULOP;
		r->left=q;
		r->right=t;
		t=r;
	}
	if(NZ(a)) {
		q=gett();
		q->op=NUMBER;
		wfloat(in,a);
		q->val=STRDUP(in);
		r=gett();
		r->op=ADDOP;
		r->left=t;
		r->right=q;
		t=r;
	}
	return t;
}

wfloat(in,d)
double d;
char *in;
{
	int i,j,k;
	if(d==(int)d) {
		i=d;
		if(i<0)sprintf(in," %d",i);
		else sprintf(in,"%d",i);
		return;
	}
	sprintf(in," %.18e",d);
	for(i=0; in[i]; i++)if(in[i]=='e')break;
	if(in[i]!='e')return;
	if(strcmp(in+i,"e+00")==0||strcmp(in+i,"e-00")==0||strcmp(in+i,"e00")==0)in[i]=0;
	for(j=0; j<i; j++)if(in[j]!='0')k=j;
	for(j=i; in[j]; j++)in[k+j-i+1]=in[j];
	in[k+j-i+1]=0;
	if(in[1]!='-') {
		for(i=1; in[i]; i++)in[i-1]=in[i];
		in[i-1]=0;
	}
}

doccode(f,s)
FILE *f;
char *s;
{
	struct t *t;
	struct ctree *c;
	if(DEBUG)fprintf(STDOUT,"doccode(%s)\n",s);
	functok=1;
	t=expr(s);
	functok=0;
	if(t==0)return;
	c=ccode(t);
	if(DEBUG&&c)fprintf(STDOUT,"%s\n",c->text); fflush(STDOUT);
	if(f&&c)fprintf(f,"F1(%s,%d);\n",c->text,npr-1);
	freet(t);
}

struct ctree *cclog(v)
struct ctree *v;
{
	struct ctree *p;
	unsigned int i;
	char *q;
	for(q=v->text,i=0; *q; )i+= *q++;
	i%=HASHSZ;
	for(p=cbase[i]; p; p=p->next)if(strcmp(p->text,v->text)==0)break;
	if(p) {
		Cfree(v);
		return p;
	}
	v->next=cbase[i];
	cbase[i]=v;
	return v;
}

Cfree(v)
struct ctree *v;
{
	if(v==0)return;
	Cfree(v->next);
	if(v->text)free(v->text);
	free(v);
}


ddepends(ivar,ifun)
{
	if(ifun<npr)return ivar==ifun;
	ifun-=npr;
	return ddepx(ivar,functs[ifun].tf);
}

ddepx(i,t)
struct t *t;
{
	if(t==0)return 0;
	if(t->op==VARIABLE&&strcmp(t->val,pr[i].name)==0)return 1;
	if(ddepx(i,t->left)||ddepx(i,t->right))return 1;
	if(t->op==VARIABLE) {
		int j;
		for(j=0; j<npri; j++)if(strcmp(t->val,pr[j].name)==0)break;
		if(j==npri)return 0;
		if(pr[j].wts[i])return 1;
	}
	return 0;
}
#define INVNUMD (1024)
dodccode(f,sd,s,iv)
FILE *f;
char *sd,*s;
{
	struct ctree *cd,*c;
	char in[100];
	struct t *t;
	if(DEBUG)fprintf(STDOUT,"dodccode(%s,%s,%d)\n",sd,s?s:"",iv);
	c=0;
	if(s) {
		functok=1; t=expr(s); functok=0;
		c=ccode(t);
		freet(t);
	} else t=0;
	pr[iv].val=1./INVNUMD;
	functok=1; t=expr(sd); functok=0;
	cd=ccode(t);
	freet(t);
	pr[iv].val= -1./INVNUMD;
	functok=1; t=expr(sd); functok=0;
	cd=ccatvcv(cd,"-",cparens(ccode(t)));
	wfloat(in,(double)INVNUMD*2);
	strcat(in,"*");
	cd=ccatcv(in,cparens(cd));
	if(c)cd=ccatvcv(cparens(cd),"*",c);
	pr[iv].val=0;
	if(DEBUG)fprintf(STDOUT,"%s\n",cd->text);
	if(f)fprintf(f,"D(%s,%d);\n",cd->text,iv);
}

Cfreeall()
{
	int i;
	for(i=0; i<HASHSZ; i++) {
		Cfree(cbase[i]);
		cbase[i]=0;
	}
}

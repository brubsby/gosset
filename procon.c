#define PRODEBUG 0

struct pr {
	char *name,*longname;
	double *wts;
	double val;
} *pr;
int npri,nprj;
int npr;
int nfunctions;

freepr()
{
	int i;
	if(pr==0)return;
	for(i=0; i<npri; i++) {
		if(pr[i].wts)free(pr[i].wts);
		if(pr[i].name)free(pr[i].name);
		if(pr[i].longname)free(pr[i].longname);
	}
	free(pr);
	pr=0;
	npri=nprj=0;
}

dumppr(fd,text)
FILE *fd;
{
	int i,j;
	if(pr==0)return;
	fprintf(fd,"/*\n");
	for(i=0; i<npri; i++) {
		if(text)fprintf(fd,"%d ",i+100);
		fprintf(fd,"interp");
		for(j=0; j<nprj; j++)fprintf(fd,"%10.6f",pr[i].wts[j]);
		if(pr[i].name)fprintf(fd," %s",pr[i].name);
		if(pr[i].longname)fprintf(fd,"=%s",pr[i].longname);
		fprintf(fd,"\n");
	}
	fprintf(fd,"*/\n");
	fprintf(fd,"double v[%d][%d]={\n",npri,nprj);
	for(i=0; i<npri; i++) {
		fprintf(fd,"\t{");
		for(j=0; j<nprj; j++) {
			if(j)fprintf(fd,",");
			if(pr[i].wts[j]==(int)pr[i].wts[j])
				fprintf(fd,"%d",(int)pr[i].wts[j]);
			else fprintf(fd,"%.16e",pr[i].wts[j]);
		}
		fprintf(fd,"}%s\n",i==npri-1?"":",");
	}
	fprintf(fd,"};\n");
	fprintf(fd,"char *s[%d]={\n",npri);
	for(i=0; i<npri; i++)fprintf(fd,"\t\"%s\"%s\n",pr[i].name,i==npri-1?"":",");
	fprintf(fd,"};\n");
	fprintf(fd,"char *t[%d]={\n",npri);
	for(i=0; i<npri; i++) {
		fprintf(fd,"\t\"%s\"%s\n",pr[i].longname?pr[i].longname:"",i==npri-1?"":",");
	}
	fprintf(fd,"};\n");
	fprintf(fd,"#define NV %d\n",npri);
	fprintf(fd,"#define NW %d\n",nprj);
}

dumpmat(s,r,c,ne,nv,a)
char *s;
int *r,*c;
double *a;
{
	int e,v,n=nv+1;
	fprintf(STDOUT,"dumpmat ne=%d nv=%d '%s'\n",ne,nv,s);
	for(e=0; e<ne; e++) {
		for(v=0; v<n; v++)fprintf(STDOUT,"%10.6f",a[e*n+v]);
		fprintf(STDOUT,"\n");
	}
}

procon()
{
	int i,j,k,l;
	int cvsort();
	char *s;
	int e,v,n,nv,ne;
	int id,*d,*dr;
	int *r,*c;
	int nsv,nsvo,isv;
	double *a;
	double x,max,pivot;
	struct symtab *st;
	freepr();
	for(ne=k=0; k<nconstr; k++)if(ctype[k]==EQ)ne++;
	for(nv=k=0; k<nsymtab; k++)if(isvar(symtab+k))nv++;
	n=nv+1;
	a=(double*)qmalloc(ne*n*sizeof*a);
	r=(int*)qmalloc(ne*sizeof*r);
	c=(int*)qmalloc(nv*sizeof*c);
	d=(int*)qmalloc(ne*sizeof*d);
	dr=(int*)qmalloc(ne*sizeof*dr);
	for(ne=k=0; k<nconstr; k++)if(ctype[k]==EQ)r[ne++]=k;
	for(nv=k=0; k<nsymtab; k++)if(isvar(symtab+k))c[nv++]=k;
	qsort(c,nv,sizeof*c,cvsort);
	if(primedvar) {
		if(nv%2)botch();
		for(v=0; v<nv/2; v++) {
			s=STRDUP(symtab[c[v]].name);
			if(primed(s))botch();
			s=prime(s);
			st=lookup(s);
			free(s);
			if(st==0)botch();
			c[v+nv/2]=st-symtab;
		}
	}
	for(v=0; v<nv; v++)symtab[c[v]].index=v;
	for(e=0; e<ne; e++) {
		for(j=0; j<n; j++)a[e*n+j]=0;
		a[e*n+nv]=cadd[r[e]];
		for(j=0; j<cn[r[e]]; j++)
			a[e*n+constr[r[e]][j].st->index]=constr[r[e]][j].mul;
	}
	if(PRODEBUG)dumpmat("initial",r,c,ne,nv,a);
	for(e=0; e<ne; e++) {
		max=0;
		for(v=0; v<nv; v++) {
			if(a[e*n+v]>max||a[e*n+v]<-max) {
				max=a[e*n+v];
				if(max<0)max= -max;
			}
		}
		if(max==0) {
			diagnose("zero equality constraint",ctxt[r[e]]);
			goto ret;
		}
		for(v=0; v<n; v++)a[e*n+v]/=max;
	}
	if(PRODEBUG)dumpmat("scaled",r,c,ne,nv,a);
	for(id=0; id<ne; id++) {
		max=0;
		for(v=0; v<nv; v++) {
			for(i=0; i<id; i++)if(d[i]==v)break;
			if(i<id)continue;
			if(!elim(c[v])||primed(symtab[c[v]].name))continue;
			for(e=0; e<ne; e++) {
				for(i=0; i<id; i++)if(e==dr[i])break;
				if(i<id)continue;
				if(a[e*n+v]>max||a[e*n+v]<-max) {
					max=a[e*n+v];
					j=v;
					k=e;
					if(max<0)max= -max;
				}
			}
		}
		if(PRODEBUG)fprintf(STDOUT,"\npivot equality %d variable %d %f\n",k,j,a[k*n+j]);
		if(max<SMALL) {
			diagnose("no good 'range' variable to eliminate","");
			goto ret;
		}
		d[id]=j;
		dr[id]=k;
		pivot=a[k*n+j];
		for(e=0; e<ne; e++) {
			if(e==k)continue;
			x=a[e*n+j]/pivot;
			for(v=0; v<n; v++) {
				a[e*n+v]-=x*a[k*n+v];
			}
		}
		for(v=0; v<n; v++)a[k*n+v]/=pivot;
		if(primedvar) {
			dr[id+1]=k+1;
			if(primed(symtab[c[j]].name))botch();
			s=prime(STRDUP(symtab[c[j]].name));
			for(i=0; i<nv; i++)
				if(STRCMP(s,symtab[c[i]].name)==0)break;
			if(i>=nv)botch();
			free(s);
			d[id+1]=i;
			id++;
			k=dr[id]; j=d[id];
			pivot=a[k*n+j];
			if(!NZ(pivot)) {
				fprintf(STDOUT,"can't pivot primed var!\n");
				dumpmat("botch!",r,c,ne,nv,a);
				EXIT(1);
			}
			for(e=0; e<ne; e++) {
				if(e==k)continue;
				x=a[e*n+j]/pivot;
				for(v=0; v<n; v++) {
					a[e*n+v]-=x*a[k*n+v];
				}
			}
			for(v=0; v<n; v++)a[k*n+v]/=pivot;
		}
		if(PRODEBUG)dumpmat("pivoted",r,c,ne,nv,a);
	}
	j=0;
	for(e=0; e<ne; e++) {
		for(v=k=0; v<nv; v++)if(NZ(a[e*n+v]))k++;
		if(k==1)j++;
	}
	if(j) {
		fprintf(STDOUT,"\n\nequalities establish values for %d variables\n",j);
		for(e=0; e<ne; e++) {
			for(v=k=0; v<nv; v++)if(NZ(a[e*n+v]))k++;
			if(k>1)continue;
			for(v=0; v<nv; v++)if(NZ(a[e*n+v]))break;
			if(v<nv) {
				fprintf(STDOUT,"%s",symtab[c[v]].name);
				if(symtab[c[v]].longname)
					fprintf(STDOUT," %s",symtab[c[v]].longname);
				fprintf(STDOUT,"=%15.11f\n",
					symtab[c[v]].add-a[e*n+nv]*symtab[c[v]].mul);
			}
		}
		if(0)diagnose("degenerate problem","");
	}
	nsv=nv-ne;
	nsvo=nsv+1;
	npri=nv; nprj=nsvo;
	npr=nprj-1;
	pr=(struct pr*)qmalloc(npri*sizeof*pr);
	for(i=0; i<npri; i++) {
		pr[i].wts=0;
		pr[i].name=0;
		pr[i].longname=0;
	}
	for(v=isv=0; v<nv; v++) {
		for(i=0; i<ne; i++)if(d[i]==v)break;
		if(i<ne) {
			symtab[c[v]].index= -1-i;
			continue;
		}
		symtab[c[v]].index=isv++;
	}
	if(isv<nsv)botch();
	for(v=0; v<nv; v++) {
		pr[v].name=STRDUP(symtab[c[v]].name);
		pr[v].longname=STRDUP(symtab[c[v]].longname);
		pr[v].wts=(double*)qmalloc(nsvo*sizeof*pr[v].wts);
		for(i=0; i<nsvo; i++)pr[v].wts[i]=0;
		if(symtab[c[v]].index<0) {
			for(k=0; k<ne; k++)if(d[k]==v)break;
			if(k==ne)botch();
			if(k!= -symtab[c[v]].index-1)botch();
			k=dr[k];
			symtab[c[v]].wts=(double*)qmalloc(nprj*sizeof
						*symtab[c[v]].wts);
			for(i=0; i<nprj; i++)symtab[c[v]].wts[i]=0;
			for(i=0; i<nv; i++) {
				if(!NZ(a[k*n+i]))continue;
				j=symtab[c[i]].index;
				if(j<0) {
					if(NZ(1-a[k*n+i]))botch();
					if(i!=v)botch();
					continue;
				}
				if(i==v)botch();
				pr[v].wts[j]= -symtab[c[v]].mul*a[k*n+i];
				symtab[c[v]].wts[j]= -a[k*n+i];
			}
			pr[v].wts[nsv]=symtab[c[v]].add-symtab[c[v]].mul*a[k*n+nv];
			symtab[c[v]].wts[nsv]= -a[k*n+nv];
			continue;
		}
		j=symtab[c[v]].index;
		pr[v].wts[j]=symtab[c[v]].mul;
		pr[v].wts[nsv]=symtab[c[v]].add;
	}
	for(k=0; k<ne; k++) {
		if(nconstr>=NCONSTR-2) {
			diagnose("implied constraint: excess constraints","");
			goto ret;
		}
		v=d[k];
		for(i=j=0; i<nsv; i++)if(NZ(pr[v].wts[i]))j++;
		constr[nconstr]=(struct constr*)qmalloc(j*sizeof*constr[nconstr]);
		constr[nconstr+1]=(struct constr*)qmalloc(j*sizeof*constr[nconstr+1]);
		l=0;
		for(i=0; i<nsv; i++) {
			if(!NZ(pr[v].wts[i]))continue;
			for(j=0; j<nv; j++)if(symtab[c[j]].index==i)break;
			if(j==nv)botch();
			constr[nconstr][l].st=symtab+c[j];;
			constr[nconstr][l].mul=symtab[c[v]].wts[i];
			constr[nconstr+1][l].st=symtab+c[j];
			constr[nconstr+1][l].mul= -symtab[c[v]].wts[i];
			l++;
		}
		cn[nconstr]=cn[nconstr+1]=l;
		cadd[nconstr]=1+symtab[c[v]].wts[nsv];
		cadd[nconstr+1]=1-symtab[c[v]].wts[nsv];
		ctype[nconstr]=ctype[nconstr+1]=GE;
		ctxt[nconstr]=cat(ctxt[r[dr[k]]],"");
		ctxt[nconstr+1]=cat(ctxt[r[dr[k]]],"");
		nconstr+=2;
	}
	dumpconstr();
	if(primedvar) {
		k=0;
		if(npr%2||npri%2) {
			fprintf(STDOUT,"botch coords not even %d %d\n",npri,npr);;
			EXIT(1);
		}
		for(i=0; i<npri/2; i++) {
			for(j=npr/2; j<npr; j++) {
				if(NZ(pr[i].wts[j]))k++;
			}
		}
		for(i=npri/2; i<npri; i++) {
			for(j=0; j<npr/2; j++) {
				if(NZ(pr[i].wts[j]))k++;
			}
		}
		if(k>0) {
			fprintf(STDOUT,"block diagonal corruption!\n");
			dumppr(STDOUT,0);
			EXIT(1);
		}
		sortconstr();
	}
ret:;
	free(dr); free(d); free(c); free(r); free(a);
}

dumptag(f)
FILE *f;
{
	int i,j,k;
	struct symtab *st;
	for(i=0; i<npri; i++) {
		st=lookup(pr[i].name);
		if(st==0)botch();
		if(st->type!=DISCTXT)continue;
		fprintf(f,"char *tag%d[]={\n",i);
		fprintf(f,"\t");
		for(j=0; j<st->ndiscrete; j++) {
			fprintf(f,"\"%s\",",st->discrete[j].tag);
		}
		fprintf(f,"0};\n");
	}
	fprintf(f,"char **dtag[%d]={\n",npri);
	for(i=0; i<npri; i++) {
		st=lookup(pr[i].name);
		if(st==0)botch();
		if(st->type!=DISCTXT) {
			fprintf(f,"\t0%s\n",i==npri-1?"":",");
			continue;
		}
		fprintf(f,"\ttag%d%s\n",i,i==npri-1?"":",");
	}
	fprintf(f,"};\n");
}

dumpsphere(f)
FILE *f;
{
	int i,j,k;
	struct symtab *st;
	for(i=k=0; i<npri; i++) {
		st=lookup(pr[i].name);
		if(st==0)botch();
		if(st->type!=SPHERE)continue;
		for(j=0; j<st->nsphere; j++) {
			if(st->sphere[j]<st)break;
		}
		if(j<st->nsphere)continue;
		fprintf(f,"static int sph%d[%d]={",k++,st->nsphere+1);
		for(j=0; j<st->nsphere; j++) {
			if(j)fprintf(f,",");
			fprintf(f,"%d",st->sphere[j]->index);
		}
		fprintf(f,",-1};\n");
	}
	fprintf(f,"int *sph[%d]={",k+1);
	for(i=0; i<k; i++) {
		fprintf(f,"sph%d,",i);
	}
	fprintf(f,"0};\n");
}

printpr(f)
FILE *f;
{
	int i,j;
	if(pr==0)return;
	fprintf(f,"\nusing %d variables on -1,1: ",npr);
	for(i=0; i<npr; i++)fprintf(f," A(%d)",i);
	fprintf(f,"\n\n");
	for(j=0; j<npr; j++) {
		fprintf(f,"   A(%d)  ",j);
		if(j<10)fprintf(f," ");
	}
	fprintf(f,"  constant\n");
	for(i=0; i<npri; i++) {
		for(j=0; j<nprj; j++)fprintf(f,"%10.6f",pr[i].wts[j]);
		if(pr[i].name)fprintf(f," %s",pr[i].name);
		if(pr[i].longname)fprintf(f," %s",pr[i].longname);
		fprintf(f,"\n");
	}
}

printppr(f)
FILE *f;
{
	int i,j;
	if(pr==0)return;
	if(primedvar==0)return;
	fprintf(STDOUT,"\n");
	for(i=npri; i<2*npri; i++) {
		for(j=0; j<nprj; j++)fprintf(f,"%10.6f",pr[i].wts[j]);
		if(pr[i].name)fprintf(f," %s",pr[i].name);
		if(pr[i].longname)fprintf(f," %s",pr[i].longname);
		fprintf(f,"\n");
	}
}

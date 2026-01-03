#define REMOVE 1
#define RMXDEBUG 0
#define REBLOCK 1

double *pcon;
int npcon;
int hpcon;

rmcon()
{
	int i,j,k,l,m,n;
	struct symtab *st;
	double diff;
	double aa[NFIELDS];
	if(skipconstr)return;
	for(k=0; k<nconstr; k++) {
		if(cn[k]<=0)continue;
		if(ctype[k]==EQ)continue;
		for(i=0; i<nsymtab; i++)symtab[i].mark=0;
		n=cn[k];
		m=0;
		for(i=0; i<n; i++) {
			st=constr[k][i].st;
			if(st->type!=SPHERE) {
				aa[m++]=constr[k][i].mul;
				continue;
			}
			if(st->mark)continue;
			for(j=0; j<st->nsphere; j++) {
				if(st->sphere[j]->mark)break;
			}
			if(j<st->nsphere)continue;
			for(j=0; j<st->nsphere; j++)st->sphere[j]->mark=1+i;
			diff=0;
			for(j=i; j<n; j++) {
				if(constr[k][j].st->mark==1+i) {
					diff+=constr[k][j].mul*constr[k][j].mul;
				}
			}
			diff=sqrt(diff);
			aa[m++]=diff;
		}
		diff=cadd[k];
		for(j=0; j<m; j++)
			if(aa[j]>0)diff-=aa[j]; else diff+=aa[j];
		if(REMOVE&&diff>-SMALL) {
			fprintf(STDOUT,"unnecessary constraint removed for %s\n",
				ctxt[k]);
			cn[k]= -1;
		}
	}
}

progconstr(f)
FILE *f;
{
	int i,j,k,l;
	int nprm;
	int momvar;
	double *d,*dd;
	if(primedvar)nprm=npr/2;
	else nprm=npr;

	/* set up momsym A(.)' symmetry structure for moments */
	if(momsym.odd)free(momsym.odd);
	momsym.odd=(char*)qmalloc(nprm*sizeof*momsym.odd);
	for(i=0; i<nprm; i++)momsym.odd[i]=1;
	if(momsym.con)free(momsym.con);
	momsym.con=(double*)qmalloc((nprm+1)*nconstr*sizeof*momsym.con);
	momsym.ncon=0;
	if(momsym.st)free(momsym.st);
	momsym.st=(struct symtab**)qmalloc(nprm*sizeof*momsym.st);

	if(pcon)free(pcon);
	pcon=(double*)qmalloc(nprj*nconstr*sizeof*pcon);
	npcon=0;
	if(xmom) {
		for(k=0; k<nxmom; k++)if(xmom[k].moms)free(xmom[k].moms);
		free(xmom);
	}
	xmom=(struct xmom*)qmalloc(nprm*sizeof*xmom);
	nxmom=nprm;
	for(i=0; i<nprm; i++)xmom[i]=zeroxmom;
	d=(double*)qmalloc(nprj*sizeof*d);
	if(useused) {
		fprintf(f,"#if INTEGRATE==0\n");
		fprintf(f,"if(");
		usecond(f,0);
		fprintf(f,") {\n");
		fprintf(f,"#endif\n");
	}
	for(k=0; k<nconstr; k++) {
		if(ctype[k]==EQ)continue;
		if(cn[k]<=0)continue;
		for(j=0; j<nprj; j++)d[j]=0;
		d[nprj-1]=cadd[k];
		for(i=0; i<cn[k]; i++) {
			j=constr[k][i].st->index;
			if(j<0) {
				dd=constr[k][i].st->wts;
				for(j=0; j<nprj; j++)d[j]+=dd[j]*constr[k][i].mul;
				continue;
			}
			if(j>=nprj)botch();
			d[j]+=constr[k][i].mul;
		}
		for(i=0; i<nprj; i++)if(NZ(d[i]))break;
		if(i==nprj)continue;
		if(i==nprj-1) {
			if(d[i]>= -SMALL)continue;
			diagnose("impossible constraint",ctxt[k]);
		}
		momvar=1;
		if(primedvar) {
			if(i>=npr/2)fprintf(f,"#if MOMENTS==1\n");
			else {
				fprintf(f,"#if MOMENTS==0\n");	
				momvar=0;
			}
		}
		fprintf(f,"#undef CNAME\n#define CNAME \"%s\"\n",ctxt[k]);
		fprintf(f,"CONSTRAINT(");
		l=0;
		if(NZ(d[nprj-1])) {
			fprintf(f,"(%.16e)",d[nprj-1]);
			l++;
		}
		for(i=0; i<nprj-1; i++) {
			if(NZ(d[i])) {
				if(l++)fprintf(f,"+");
				fprintf(f,"(%.16e)*A(%d)",d[i],i%nprm);
				if(!primedvar||i>=nprm)xmom[i%nprm].inconstr++;
			}
		}
		fprintf(f,");\n");
		for(i=0; i<nprj-1; i++) {
			if(NZ(d[i])&&deriv(i)) {
				fprintf(f,"GRADIENT(%.16e,%d);\n",d[i],i%nprm);
			}
		}
		for(i=0; i<nprj; i++)pcon[npcon*nprj+i]=d[i];
		npcon++;
		if(primedvar)fprintf(f,"#endif\n");

	/* copy out primed constraint matrix momsym.con */
		if(momvar) {
			for(i=0; i<nprm+1; i++)
				momsym.con[momsym.ncon*(nprm+1)+i]=0;
			for(i=0; i<nprj-1; i++)if(NZ(d[i])) {
				momsym.con[momsym.ncon*(nprm+1)+i%nprm]=d[i];
				momsym.odd[i%nprm]=0;
			}
			if(NZ(d[nprj-1]))
				momsym.con[momsym.ncon*(nprm+1)+nprm]=d[nprj-1];
			momsym.ncon++;
		}
	}
	if(useused) {
		fprintf(f,"#if INTEGRATE==0\n");
		fprintf(f,"};\n");
		fprintf(f,"#endif\n");
	}
	free(d);
}

rmconx()
{
	int i,j,k,l,m,n;
	double a[NFIELDS],b[NFIELDS];
	int v[NFIELDS],cid[NCONSTR];
	double diff;
	struct symtab *st;
	double *cs;
	char *cdom;
	int ci;
	int cisave; double *cssave;
	if(skipconstr)return;
	ci=0;
	cs=(double*)qmalloc(nconstr*nprj*sizeof*cs);
	for(k=0; k<nconstr; k++) {
		if(cn[k]<=0)continue;
		if(ctype[k]==EQ)continue;
		n=cn[k];
		for(i=0; i<npr; i++)b[i]=0;
		b[npr]=cadd[k];
		m=0;
		for(i=0; i<n; i++) {
			st=constr[k][i].st;
			if(st->index>=0) {
				b[st->index]+=constr[k][i].mul;
				continue;
			}
			for(j=0; j<nprj; j++) {
				b[j]+=constr[k][i].mul*st->wts[j];
			}
		}
		for(i=0; i<nsymtab; i++)symtab[i].mark=0;
		for(j=0; j<nprj; j++)if(!NZ(b[j]))b[j]=0;
		for(j=0; j<npr; j++) {
			if(b[j]==0)continue;
			for(i=0; i<nsymtab; i++) {
				if(isvar(symtab+i)&&symtab[i].index==j)
					break;
			}
			if(i>=nsymtab)botch();
			st=symtab+i;
			if(st->type!=SPHERE) {
				a[m++]=b[j];
				continue;
			}
			for(i=0; i<st->nsphere; i++) {
				if(st->sphere[i]->mark==k+1)break;
			}
			if(i<st->nsphere)continue;
			diff=0;
			for(i=0; i<st->nsphere; i++) {
				st->sphere[i]->mark=k+1;
				if(st->sphere[i]->index<0)botch();
				diff+=b[st->sphere[i]->index]*b[st->sphere[i]->index];
			}
			diff=sqrt(diff);
			a[m++]=diff;
		}
		diff=b[npr];
		for(j=0; j<m; j++)if(a[j]>0)diff-=a[j]; else diff+=a[j];
		if(diff>-SMALL&&REMOVE) {
			fprintf(STDOUT,"unnecessary expanded constraint removed for %s\n",
				ctxt[k]);
			cn[k]= -1;
		}
		else {
			for(j=0; j<nprj; j++)cs[ci*nprj+j]=b[j];
			cid[ci]=k;
			/* check if duplicate */
			for(j=0; j<ci; j++) {
				for(i=0; i<nprj; i++) {
					if(NZ(cs[ci*nprj+i]-cs[j*nprj+i]))
						break;
				}
				if(i==nprj) {
					fprintf(STDOUT,"duplicate constraint removed for %s\n",ctxt[k]);
					cn[k]= -1;
					goto noincr;
				}
			}
			ci++;
		noincr:;
		}
	}
	cdom=(char*)qmalloc(ci*ci*sizeof*cdom);

	cisave=ci; cssave=cs;
#if REBLOCK
	ci=0;
	while(reblock(cisave,cssave,&ci,&cs,cid)) { /* virtual indent */
#endif

	for(i=0; i<ci; i++)for(j=0; j<ci; j++)cdom[i*ci+j]=0;
	for(j=m=0; j<npr; j++) {
		for(i=0; i<ci; i++)if(cs[i*nprj+j])break;
		if(i<ci)v[m++]=j;
	}
	if(RMXDEBUG) {
		fprintf(STDOUT,"removex: ci=%d constraints:\n",ci);
		for(i=0; i<ci; i++) {
			fprintf(STDOUT,"%d",i);
			for(j=0; j<nprj; j++)fprintf(STDOUT,"%10.6f",cs[i*nprj+j]);
			fprintf(STDOUT,"\n");
		}
		fprintf(STDOUT,"v[0:%d]=",m);
		for(i=0; i<m; i++)fprintf(STDOUT," %d",v[i]); fprintf(STDOUT,"\n");
	}
	l=1<<m;
	for(n=0; n<l; n++) {
		for(k=0; k<ci; k++)b[k]=cs[k*nprj+npr];
		for(i=0; i<m; i++) {
			j=v[i];
			if((1<<i)&n) {
				for(k=0; k<ci; k++)b[k]+=cs[k*nprj+j];
			}
			else {
				for(k=0; k<ci; k++)b[k]-=cs[k*nprj+j];
			}
		}
		for(i=0; i<ci; i++)for(j=0; j<ci; j++) {
			if(b[i]<b[j]-SMALL)cdom[i*ci+j]=1;
		}
		for(i=0; i<ci; i++)if(b[i]>-SMALL)cdom[i*ci+i]=1;
	}
	for(i=0; i<ci; i++) {
		if(cdom[i*ci+i]==0) {
			compline=NLINES;
			diagnose("constraint is never satisfied",ctxt[cid[i]]);
		}
		for(j=0; j<ci; j++) {
			if(cdom[i*ci+j]&&!cdom[j*ci+i]) {
				if(REMOVE==0)continue;
				if(cn[cid[j]]<=0)continue;
				cn[cid[j]]= -1;
				fprintf(STDOUT,"remove %s dominated by %s\n",ctxt[cid[j]],
					ctxt[cid[i]]);
			}
		}
	}

#if REBLOCK
	} /* end reblock while */
#endif

	free(cdom); free(cs);
}

printcon(f,text)
FILE *f;
{
	int i,j,k;
	if(npcon>0)fprintf(f,"\n");
	for(k=j=0; k<nconstr; k++) {
		if(cn[k]<=0)continue;
		if(ctype[k]==EQ)continue;
		if(j>=npcon)botch();
		if(text)fprintf(f,"%d constr",200+j);
		for(i=0; i<nprj; i++)fprintf(f,"%10.6f",pcon[j*nprj+i]);
		fprintf(f," %s\n",ctxt[k]);
		j++;
	}
}

progprcon(f)
FILE *f;
{
	int i,j,k;
	for(k=j=0; k<nconstr; k++) {
		if(cn[k]<=0)continue;
		if(ctype[k]==EQ)continue;
		if(j>=npcon)botch();
		fprintf(f,"static double pcon%d[%d]={",j,nprj);
		for(i=0; i<nprj; i++) {
			if(!NZ(pcon[j*nprj+i]-(int)pcon[j*nprj+i]))
				fprintf(f,"%d",(int)pcon[j*nprj+i]);
			else fprintf(f,"%.16e",pcon[j*nprj+i]);
			if(i<nprj-1)fprintf(f,",");
		}
		fprintf(f,"};\n");
		j++;
	}
	fprintf(f,"double *pcon[%d]={\n\t",npcon+1);
	for(i=0; i<j; i++)fprintf(f,"pcon%d,",i);
	fprintf(f,"0};\n");
	fprintf(f,"char *pcontxt[%d]={\n",npcon+1);
	for(k=j=0; k<nconstr; k++) {
		if(cn[k]<=0)continue;
		if(ctype[k]==EQ)continue;
		fprintf(f,"\t\"%s\",\n",ctxt[k]);
		j++;
	}
	fprintf(f,"0};\n");
}


halfpr()
{
	int i,j,k;
	int hp;
	if(primedvar==0)return;
	if(npr%2)botch();
	hp=npr/2;
	for(i=0; i<npri/2; i++) {
		for(j=hp; j<npr; j++)if(NZ(pr[i].wts[j]))botch();
		pr[i].wts[hp]=pr[i].wts[npr];
	}
	for(i=npri/2; i<npri; i++) {
		for(j=0; j<hp; j++)if(NZ(pr[i].wts[j]))botch();
		for(j=0; j<hp; j++)pr[i].wts[j]=pr[i].wts[j+hp];
		pr[i].wts[hp]=pr[i].wts[npr];
	}
}

halfpcon()
{
	int i,j,k,l;
	int hp,hpo;
	int hpcon;
	if(primedvar==0)return npcon;
	hpcon= -1;
	if(npr%2)botch();
	hp=npr/2;
	hpo=hp+1;
	for(i=0; i<npcon; i++) {
		for(j=k=l=0; j<npr; j++) {
			if(NZ(pcon[i*nprj+j])) {
				if(j>=hp)k++;
				else l++;
			}
		}
		if(k==0) {
			for(j=0; j<hp; j++)pcon[i*hpo+j]=pcon[i*nprj+j];
			pcon[i*hpo+hp]=pcon[i*nprj+npr];
		}
		else {
			for(j=0; j<hp; j++)pcon[i*hpo+j]=pcon[i*nprj+j+hp];
			pcon[i*hpo+hp]=pcon[i*nprj+npr];
		}
		if(k==0&&l!=0)hpcon=i;
	}
	return hpcon+1;
}

halfconstr()
{
	int i,j,k,l,m;
	int hconstr= -1;
	if(primedvar==0)return nconstr;
	m= -1;
	for(k=0; k<nconstr; k++) {
		if(cn[k]<=0)continue;
		if(ctype[k]==EQ)continue;
		for(i=l=0; i<cn[k]; i++) {
			if(primed(constr[k][i].st->name))l++;
		}
		if(l!=0&&l!=cn[k])botch();
		if(l==0)hconstr=k;
		if(l&&m<0)m=k;
	}
	if(m>=0&&m<hconstr+1)botch();
	return hconstr+1;
}
printpcon(f,text)
FILE *f;
{
	int i,j,k;
	if(primedvar==0)return;
	if(hpcon>npcon)fprintf(f,"\n");
	for(k=nconstr,j=npcon; k<hconstr; k++) {
		if(cn[k]<=0)continue;
		if(ctype[k]==EQ)continue;
		if(j>=hpcon)botch();
		if(text)fprintf(f,"%d constr",300+j);
		for(i=0; i<nprj; i++)fprintf(f,"%10.6f",pcon[j*nprj+i]);
		fprintf(f," %s\n",ctxt[k]);
		j++;
	}
}

dumpcondiscr(f)
FILE *f;
{
	int dinc=0;
	int cont=0;
	double prod=1;
	struct symtab *st;
	int i,j,k;
	fprintf(f,"#define NCONSTR %d\n",npcon);
	for(k=0; k<nsymtab; k++) {
		st=symtab+k;
		if(st->index<0||st->index>=npr)continue;
		if(st->type==SPHERE||st->type==RANGE)cont++;
		if(st->type!=DISCTXT&&st->type!=DISCNUM)continue;
		for(i=0; i<npcon; i++)if(NZ(pcon[i*nprj+st->index]))dinc++;
		if(prod<(1<<30))prod*=st->ndiscrete;
	}
	fprintf(f,"#define DINC %d\n",dinc);
	fprintf(f,"#define CONTINUOUS %d\n",cont);
	fprintf(f,"#define PRODUCT %d\n",(int)(prod>(1<<30)?(1<<30):prod));
}

reblock(ci,cs,pci,pcs,cid)
int ci;
double *cs;
int *pci;
double **pcs;
int *cid;
{
	int i,j,k,l,m,kk;
	double t;
	if(*pcs+nprj**pci>=cs+nprj*ci) {
		*pci=ci;
		*pcs=cs;
		return 0;
	}
	k=(*pcs+*pci*nprj-cs)/nprj;
	l=k+1;
	for(kk=k; kk<l&&kk<ci; kk++) {
		for(j=0; j<npr; j++) {
			if(cs[kk*nprj+j]==0)continue;
			for(i=l; i<ci; i++) {
				if(cs[i*nprj+j]) {
					for(m=0; m<nprj; m++) {
						t=cs[l*nprj+m];
						cs[l*nprj+m]=cs[i*nprj+m];
						cs[i*nprj+m]=t;
					}
					m=cid[i]; cid[i]=cid[l]; cid[l]=m;
					l++;
				}
			}
		}
	}
	*pci=l-k;
	*pcs=cs+k*nprj;
	for(i=0; i<l-k; i++)cid[i]=cid[i+k];
	return 1;
}

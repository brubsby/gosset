#include "./Mheader.h"
cdefines()
{
	if(pass==0)
		diagnose("need keyword: range sphere discrete constraint start use set samplecv cmatrix code or model.",
			f[0]);
}


cmdbreakout(s,dir)
char *s;
char *dir;
{
	int i,j,k;
	char *q;
	static char *expand[] = {"check","dcheck","acheck","get","dv","pv","pcheck","iv","av",
				"interp","search","list","echo",
				"bv","bcheck","ev","echeck","jv","jcheck",
				"cv","ccheck","fv","fcheck","icheck",
				0};
	breakout(s);
	if(dir==0)return Void;
	for(i=0; expand[i]; i++)if(strcmp(f[0],expand[i])==0)break;
	if(!expand[i])return Void;
	for(k=1; f[k]; k++)
		if(metachar(f[k]))k=expanded(k,f[k],dir);
}

metachar(s)
char *s;
{
	while(*s)if(*s=='*'||*s=='?'||*s++=='[')return 1;
	return 0;
}

match(s,p)
char *s,*p;
{
	while(*s&&*p) {
		if(*p== *s||*p=='?') { s++; p++; continue; }
		if(*p=='['&&inclass(*s,p+1)) { s++; while(*p&&*p++!=']'); continue; }
		if(*p=='*')return match(s,p+1)||match(s+1,p)||match(s+1,p+1);
		return 0;
	}
	return !*p&&!*s;
}

inclass(c,p)
char *p;
{
	if(*p=='^')return !inclass(c,p+1);
	while(*p&&*p!=']') {
		if(p[1]=='-') {
			if(c>=p[0]&&c<=p[2])return 1;
			if(c>=p[2]&&c<=p[0])return 1;
			c+=2;
		}
		else if(c== *p)return 1;
		p++;
	}
	return 0;
}

expanded(k,s,dir)
char *s,*dir;
{
	int i,j,n;
	FILE *p;
	char in[1024];
	struct ll {
		struct ll *next;
		char *s;
	} *ll=0,*l,*mm,*m;
	char *ar,*mem;
	if(member(s)) {
		ar=memberar;
		mem=memberfi;
	}
	else {
		ar=s;
		mem=0;
	}
	if(slashed(ar))sprintf(in,"cd %s; ls -d %s",dir,ar);
	else sprintf(in,"ls %s",dir);
	if(!(p=popen(in,"r")))return k;
	while(fgets(in,sizeof in,p)) {
		if(*in)in[strlen(in)-1]=0;
		if(!match(in,ar))continue;
		l=(struct ll*)qmalloc(sizeof*l);
		l->next=ll;
		l->s=STRDUP(in);
		ll=l;
	}
	pclose(p);
	if(mem) {
		mm=ll; ll=0;
		for(m=mm; m; m=m->next) {
			if(!isarch(dir,m->s))continue;
			if(m->s[0]=='/')sprintf(in,"ar t %s",m->s);
			else sprintf(in,"ar t %s/%s",dir,m->s);
			if(p=popen(in,"r")) {
				while(fgets(in,sizeof in,p)) {
					if(*in)in[strlen(in)-1]=0;
					if(!match(in,mem))continue;
					l=(struct ll*)qmalloc(sizeof*m);
					l->s=(char*)qmalloc(strlen(m->s)+1+strlen(in)+1+1);
					sprintf(l->s,"%s(%s)",m->s,in);
					l->next=ll;
					ll=l;
				}
				pclose(p);
			}
		}
		for(m=mm; m; m=mm) {
			mm=m->next;
			free(m->s);
			free(m);
		}
	}
	n=0; for(l=ll; l; l=l->next)n++;
	if(--n<0)return k;
	for(j=k; j<NFIELDS&&f[j]; j++);
	if(j+n>=NFIELDS)return k;
	for(i=0; i<n; i++) {
		if(f[j+i])free(f[j+i]);
		f[j+i]=0;
	}
	for(i=j; i>k; i--)f[i+n]=f[i];
	m=0; for(l=ll; l; l=ll) {
		ll=l->next;
		l->next=m;
		m=l;
	}
	for(l=m; l; l=ll) {
		ll=l->next;
		f[k++]=l->s;
		free(l);
	}
	return k;
}

slashed(s)
char *s;
{
	while(*s)if(*s++=='/')return 1;
	return 0;
}


char *csampsubst(code)
char *code;
{
	char buf[32],*p,*b,*s,*pb,*x;
	struct symtab *st;
	int add;
	s=code;
	pb=STRDUP(s);
	add=0;
	p=pb;
	while(*s) {
		while(*s&&!isalnum(*s))*p++= *s++;
		if(*s==0)break;
		b=p;
		while(isalnum(*s))*p++= *s++;
		*p=0;
		if((st=lookup(b))&&st->type==VALUE) {
			if(st->val==(int)st->val)sprintf(buf,"%.0f",st->val);
			else sprintf(buf,"%23.16e",st->val);
			add+=strlen(buf)-strlen(b);
		}
	}
	if(add>0) {
		free(pb);
		pb=(char*)malloc(strlen(code)+1+add);
		if(pb==0) {
			fprintf(STDOUT,"can't malloc string\n");
			exit(1);
		}
	}
	p=pb;
	s=code;
	while(*s) {
		while(*s&&!isalnum(*s))*p++= *s++;
		if(*s==0)break;
		b=p;
		while(isalnum(*s))*p++= *s++;
		*p=0;
		if((st=lookup(b))&&st->type==VALUE) {
			if(st->val==(int)st->val)sprintf(buf,"%.0f",st->val);
			else sprintf(buf,"%23.16e",st->val);
			x=buf; p=b; while(*x)*p++= *x++;
		}
	}
	*p=0;
	return pb;
}
csamplecv(s)
char *s;
{
	int i,k;
	if(pass!=PASSSAMPLECV)return Void;
	ccomment();
	i=cmatrix;
	if(strcmp(f[0],"samplecv")==0)cmatrix=0;
	else if(strcmp(f[0],"cmatrix")==0)cmatrix=1;
	else if(strcmp(f[0],"code")==0);
	else diagnose("expect samplecv or cmatrix or code:",f[0]);
	while(*s==' ')s++;
	while(*s&&*s!=' '&&*s!='\t')s++;
	while(*s==' ')s++;
	s=csampsubst(s);
	k=strlen(s)+2;
	if(samplecv==0) {
		samplecv=(char*)qmalloc(k);
		*samplecv=0;
	}
	else {
		samplecv=(char*)realloc(samplecv,strlen(samplecv)+k);
		if(i!=cmatrix)diagnose("only one of samplecv and cmatrix possible","");
	}
	if(samplecv==0) {
		fprintf(STDOUT,"can't realloc samplecv!");
		fflush(STDOUT);
		abort();
	}
	strcat(samplecv,s);
	strcat(samplecv,"\n");
	free(s);
}

progsamplecv(f)
FILE *f;
{
	int i,j;
	fprintf(f,"double samplecv();\n");
	for(i=0; i<nfuncts; i++) {
		j=functs[i].tf->left->val[0];
		if(j>='0'&&j<='9')continue;
		for(j=0; j<npr; j++)if(strcmp(pr[j].name,functs[i].tf->left->val)==0)break;
		if(j==npr)fprintf(f,"double %s();\n",functs[i].tf->left->val);
	}
	if(samplecv) {
		fprintf(f,"#define SAMPLECV %d\n",cmatrix+1);
		fprintf(f,"#ifdef CODE\n");
		fprintf(f,"%s",samplecv);
		if(cmatrix!=1)fprintf(f,"double cmatrix(i,j,nruns) { return i==j;}\n");
		if(cmatrix!=0)fprintf(f,"double samplecv(i,j,nruns) { return i==j;}\n");
		fprintf(f,"#endif\n");
	}
	else {
		fprintf(f,"#define SAMPLECV 0\n");
		fprintf(f,"#ifdef CODE\n");
		fprintf(f,"double samplecv(i,j,nruns) { return i==j;}\n");
		fprintf(f,"double cmatrix(i,j,nruns) { return i==j;}\n");
		fprintf(f,"#endif\n");
	}
	fprintf(f,"#ifdef PACKEDSCALE\n");
	progmuls(f);
	fprintf(f,"#endif\n");
}

progmuls(f)
FILE *f;
{
	int i,j,k;
	double mul=0;
	for(i=0; i<npr; i++) {
		for(k=0; k<nsymtab; k++) {
			if(isvar(symtab+k)&&symtab[k].index==i) {
				if(mul==0)mul=symtab[k].mul;
				else if(NZ(mul-symtab[k].mul))goto xx;
			}
		}
	}
xx:
	fprintf(f,"#define PACKSCALE %d\n",i<npr?1:0);
	fprintf(f,"static double pscale[%d]={\n",npr);
	for(i=0; i<npr; i++)
		for(k=0; k<nsymtab; k++)
			if(isvar(symtab+k)&&symtab[k].index==i)
				fprintf(f,"\t%.15e%s\n",symtab[k].mul,
					i==npr-1?"":",");
	fprintf(f,"};\n");
}

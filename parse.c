#define Void 0
#define DEBUG 0
double atof();
double varval();
#define UMINUS '~'
#define UPLUS '&'
#define MULOP '*'
#define ADDOP '+'
#define DIVOP '/'
#define SUBOP '-'
#define EXPOP '^'
#define NUMBER '#'
#define EQ '='
#define LE '<'
#define GE '>'
#define VARIABLE 'v'
#define CALL 'c'
#define ARG 'a'

#define ASSIGN 1
#define SYNONYM 2
int parsecmd;
int functok;
int COMMA=',';
char *buf;
VOID *qmalloc(n)
{
	VOID *p;
	if(n<=0)n=1;
	p=(VOID*)malloc(n);
	if(p==0) {
		fprintf(STDOUT,"can't malloc() %d bytes of memory\n",n);
		fflush(STDOUT);
		if(1)abort();
		EXIT(1);
	}
	return p;
}

char *STRDUP(s)
char *s;
{
	char *p;
	if(s==0)return 0;
	p=(char*)qmalloc(strlen(s)+1);
	strcpy(p,s);
	return p;
}

struct t {
	int op;
	struct t *left,*right;
	char *val;
} zt;

struct t *simpterm(),*term(),*arex(),*mulop(),*addop(),*expop(),*uminus(),
	*relop(),*equation(),*token(),*expr(),*arexeq(),*arguments();

struct t *gett()
{
	struct t *t;
	t=(struct t*)qmalloc(sizeof*t);
	*t=zt;
	return t;
}

struct t *simpterm()
{
	struct t *p,*q,*r;
	char *unprime();
	if(DEBUG)fprintf(STDOUT,"simpterm(%s)\n",buf);
	if(p=uminus()) {
		if(p->left=simpterm())return p;
		freet(p); return 0;
	}
	if(leftp()) {
		if((p=arexeq())==0) {
			return 0;
		}
		if(rightp()==0) {
			freet(p); return 0;
		}
		while(q=expop()) {
			if((r=simpterm())==0) {
				freet(p); freet(q); return 0;
			}
			q->left=p; q->right=r; p=q;
		}
		return p;
	}
	if((p=token())==0)return 0;
	if(functok&&leftp()) {
		char *s=buf;
		int i;
		q=arguments();
		if(!rightp()) {
			freet(p);
			freet(q);
			return 0;
		}
		r=gett();
		r->op=CALL;
		r->left=p;
		unprime(p->val);
		r->right=q;
		r->val=(char*)qmalloc(buf-s);
		for(i=0; i<buf-s-1; i++)r->val[i]=s[i];
		r->val[i]=0;
		p=r;
	}
	while(q=expop()) {
		if((r=simpterm())==0) {
			freet(p); freet(q); return 0;
		}
		q->left=p; q->right=r; p=q;
	}
	return p;
}

struct t *arguments()
{
	int commasave;
	struct t *p,*q;
	if(DEBUG)fprintf(STDOUT,"arguments(%s)\n",buf);
	commasave=COMMA;
	COMMA='.';
	if(p=arex()) {
		q=gett();
		q->op=ARG;
		q->left=p;
		if(comma())q->right=arguments();
		else q->right=0;
		p=q;
	}
	COMMA=commasave;
	return p;
}

struct t *term()
{
	struct t *p,*q,*r;
	if(DEBUG)fprintf(STDOUT,"term(%s)\n",buf);
	if((p=simpterm())==0)return 0;
	while(q=mulop()) {
		if((r=simpterm())==0) {
			freet(p); freet(q); return 0;
		}
		q->left=p; q->right=r; p=q;
	}
	return p;
}

struct t *arex()
{
	struct t *p,*q,*r;
	if(DEBUG)fprintf(STDOUT,"arex(%s)\n",buf);
	if((p=term())==0)return 0;
	while(q=addop()) {
		if((r=term())==0) {
			freet(p); freet(q); return 0;
		}
		q->left=p; q->right=r; p=q;
	}
	return p;
}

struct t *uminus()
{
	struct t *p;
	if(DEBUG)fprintf(STDOUT,"uminus(%s)\n",buf);
	if(*buf=='-') {
		buf++;
		p=gett(); p->op=UMINUS; return p;
	}
	if(*buf=='+') {
		buf++;
		p=gett(); p->op=UPLUS; return p;
	}
	return 0;
}

leftp() { if(*buf=='(')return *buf++; return 0; }

rightp() { if(*buf==')')return *buf++; return 0; }

comma() { if(*buf==',')return *buf++; return 0; }

struct t *mulop()
{
	struct t *p;
	int i;
	if(DEBUG)fprintf(STDOUT,"mulop(%s)\n",buf);
	if(*buf=='*'&&buf[1]!='*')i=MULOP;
	else if(*buf=='/')i=DIVOP;
	else return 0;
	p=gett();
	p->op=i;
	buf++;
	return p;
}

struct t *addop()
{
	struct t *p;
	int i;
	if(DEBUG)fprintf(STDOUT,"addop(%s)\n",buf);
	if(*buf=='+')i=ADDOP;
	else if(*buf=='-')i=SUBOP;
	else return 0;
	p=gett();
	p->op=i;
	buf++;
	return p;
}

struct t *expop()
{
	struct t *p;
	if(DEBUG)fprintf(STDOUT,"expop(%s)\n",buf);
	if(*buf=='^'||(*buf=='*'&&buf[1]=='*')) {
		if(*buf=='^')buf++; else buf+=2;
		p=gett();
		p->op=EXPOP;
		return p;
	}
	return 0;
}

freet(t)
struct t *t;
{
	if(t==0)return Void;
	freet(t->left);
	freet(t->right);
	if(t->val)free(t->val);
	free(t);
}

struct t *token()
{
	struct t *p;
	char *b;
	int minusc,ec,dotc,num,nume;
	int i;
	if(DEBUG)fprintf(STDOUT,"token(%s)\n",buf);
	if(*buf!='.'&&!isdigit(*buf)) {
		for(b=buf; isdigit(*b)||isalpha(*b)||*b=='.'||*b==COMMA; b++);
		if(b==buf)return 0;
		if(*b=='\'')b++;
		p=gett();
		p->op=VARIABLE;
		p->val=(char*)qmalloc(b-buf+1);
		for(i=0; i<b-buf; i++)p->val[i]=buf[i];
		p->val[i]=0;
		buf=b;
		return p;
	}
	minusc=ec=dotc=num=nume=0;
	for(b=buf; *b; b++) {
		if(isdigit(*b)) {
			if(ec==0)num++;
			else nume++;
			continue;
		}
		if(*b=='-'||*b=='+') {
			if(b[-1]!='e'&&b[-1]!='E')break;
			minusc++;
			continue;
		}
		if(*b=='.') {
			dotc++;
			if(minusc)goto formaterr;
			continue;
		}
		if(*b=='e'||*b=='E') {
			ec++;
			if(b[1]!='-'&&b[1]!='+'&&!isdigit(b[1]))
				goto formaterr;
			continue;
		}
		break;
	}
	if(ec>1||minusc>1||dotc>1)goto formaterr;
	if(num==0)goto formaterr;
	if(ec&&nume==0)goto formaterr;
	p=gett();
	p->op=NUMBER;
	p->val=(char*)qmalloc(b-buf+1);
	for(i=0; i<b-buf; i++)p->val[i]=buf[i];
	p->val[i]=0;
	buf=b;
	return p;
formaterr:
	return 0;
}

dumpt(t)
struct t *t;
{
	if(t==0) {
		fprintf(STDOUT,"NULL");
		return Void;
	}
	fprintf(STDOUT,"(%c ",t->op);
	if(t->left)dumpt(t->left);
	if(t->right)dumpt(t->right);
	if(t->val)fprintf(STDOUT,"%s",t->val);
	fprintf(STDOUT,")");
}

double evalt(t)
struct t *t;
{
	double a,b,c;
	int j;
	if(t==0)return 0;
	if(t->op==UMINUS)return -evalt(t->left);
	if(t->op==UPLUS)return evalt(t->left);
	if(t->op==MULOP)return evalt(t->left)*evalt(t->right);
	if(t->op==ADDOP)return evalt(t->left)+evalt(t->right);
	if(t->op==DIVOP) {
		a=evalt(t->left); b=evalt(t->right);
		if(b==0) {
			diagnose("division by zero","");
			return 0;
		}
		return a/b;
	}
	if(t->op==SUBOP)return evalt(t->left)-evalt(t->right);
	if(t->op==EXPOP) {
		a=evalt(t->left);
		b=evalt(t->right);
		c=a>0?a:-a;
		if(a&&b*log(a)>log(1e35)) {
			diagnose("exponent overflow","");
			return 0;
		}
		if(isint(b)) {
			if(b>=0) {
				j=b+.5;
				for(c=1; j>0; j--)c*=a;
				return c;
			}
			if(a==0) {
				diagnose("0 to neg power","");
				return 0;
			}
			j=.5-b;
			for(c=1; j>0; j--)c/=a;
			return c;
		}
		if(a<=0) {
			diagnose("log of non-positive number","");
			return 0;
		}
		return exp(b*log(a));
	}
	if(t->op==NUMBER)return atof(t->val);
	if(t->op==VARIABLE) {
		return varval(t->val);
	}
	if(t->op==EQ) {
		if(t->left->op==VARIABLE&&t->right->op==VARIABLE
			&&(SYNONYM&parsecmd)
			&&nodef(t->right->val))return evalt(t->left);
		else return evalt(t->right);
	}
	if(t->op==LE)return evalt(t->right)-evalt(t->left);
	if(t->op==GE)return evalt(t->left)-evalt(t->right);
	if(t->op==CALL) {
		diagnose("function evaluation not implemented: ",t->left->val);
		return 0;
	}
	fprintf(STDOUT,"illegal operator in evalt() %d\n",t->op);
	EXIT(1);
	return 0; /* missing return value. unquote */
}

isint(b)
double b;
{
	int i;
	if(b<-1000||b>1000)return 0;
	if(b>=0)i=b+.5; else i=.5-b;
	if(b-i<1e-10&&i-b<1e-10)return 1;
	return 0;
}

struct t *equation()
{
	struct t *p,*q,*r;
	if(DEBUG)fprintf(STDOUT,"equation(%s)\n",buf);
	if((p=arex())==0)return 0;
	if(q=relop()) {
		if((r=arexeq())==0) {
			freet(p); freet(q); return 0;
		}
		q->left=p; q->right=r;
		if(q->op==EQ&&parsecmd) {
			execequal(q);
		}
		return q;
	}
	freet(p); return 0;
}

struct t *relop()
{
	struct t *p;
	int i;
	if(DEBUG)fprintf(STDOUT,"relop(%s)\n",buf);
	if(strncmp(buf,"<=",2)==0)i=LE,buf+=2;
	else if(strncmp(buf,"<",1)==0)i=LE,buf++;
	else if(strncmp(buf,"=<",2)==0)i=LE,buf+=2;
	else if(strncmp(buf,">=",2)==0)i=GE,buf+=2;
	else if(strncmp(buf,">",1)==0)i=GE,buf++;
	else if(strncmp(buf,"=>",2)==0)i=GE,buf+=2;
	else if(strncmp(buf,"=",1)==0)i=EQ,buf++;
	else return 0;
	p=gett();
	p->op=i;
	return p;
}

struct t *expr(s)
char *s;
{
	struct t *p;
	if(DEBUG)fprintf(STDOUT,"expr(%s)\n",s);
	buf=s;
	p=arex();
	if(p==0||(*buf!=' '&&*buf)) {
		buf=s;
		if(p)free(p);
		p=equation();
	}
	if((*buf!=' '&&*buf)) {
		if(p)free(p);
		return 0;
	}
	return p;
}

struct t *arexeq()
{
	struct t *p;
	char *bufsv;
	if(DEBUG)fprintf(STDOUT,"arexeq(%s)\n",buf);
	bufsv=buf;
	p=arex();
	if(p==0||*buf=='=') {
		if(p)freet(p);
		buf=bufsv;
		p=equation();
	}
	return p;
}

sametree(t,u)
struct t *t,*u;
{
	if(!t&&!u)return 1;
	if(!t||!u)return 0;
	if(t->op!=u->op)return 0;
	if(t->val) {
		if(!u->val)return 0;
		if(strcmp(t->val,u->val)!=0)return 0;
	}
	else if (u->val)return 0;
	if(!sametree(t->left,u->left))return 0;
	return sametree(t->right,u->right);
}

struct t *duptree(t)
struct t *t;
{
	struct t *p;
	if(!t)return 0;
	p=gett();
	p->op=t->op;
	p->val=STRDUP(t->val);
	p->right=duptree(t->right);
	p->left=duptree(t->left);
	return p;
}

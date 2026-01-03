#!/bin/sh
# script to generate gosset programs that go with codelib.a codes
#
# to see the script associated with solutions starting with Lc.6
#	$ genlib.sh Lc.6
#	Lc.6
#	10 range a1 a2 a3 a4 a5 a6
#	20 model 1+a1+a2+a3+a4+a5+a6
#	30 comment optimize type=i
#
# to generate codelibprog.a
# 	$ genlib.sh codelib
#
#	codelibprog.a will containt programs for all solutions in codelib.a
#
generate() {
	P=`echo $1|awk '{split($1,a,"."); print a[1]}'`
	M=`echo $1|awk '{split($1,a,"."); print a[2]}'`
	case $P in
	s)
		echo $M|awk '{ m=$1;
			printf("10 sphere");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2\n30 comment optimize type=i\n");
		}'
		;;
	c)
		echo $M|awk '{ m=$1;
			printf("10 range");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2\n30 comment optimize type=i\n");
		}'
		;;
	E)
		echo $M|awk '{ m=$1;
			printf("10 discrete");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model 1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf("\n30 comment optimize type=d\n");
		}'
		;;
	Lc)
		echo $M|awk '{ m=$1;
			printf("10 range");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model 1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf("\n30 comment optimize type=i\n");
		}'
		;;
	Lcj)
		echo $M|awk '{ m=$1;
			printf("10 range");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model 1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf("\n30 comment optimize type=j\n");
		}'
		;;
	Ls)
		echo $M|awk '{ m=$1;
			printf("10 sphere");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model 1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf("\n30 comment optimize type=i\n");
			printf("40 comment Available in closed form!\n");
			printf("50 comment See manual, optlinsphere.c\n");
		}'
		;;
Lsj)
		echo $M|awk '{ m=$1;
			printf("10 sphere");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model 1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf("\n30 comment optimize type=j\n");
			printf("40 comment Available in closed form!\n");
			printf("50 comment See manual, optlinsphere.c\n");
		}'
		;;
	d)
		echo $M|awk '{ m=$1;
			printf("10 discrete");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2");
			for(i=1; i<=m; i++)printf("-a%d^2",i);
			printf("\n30 comment optimize type=i\n");
		}'
		;;
	OA)
		echo $M|awk '{ m=$1;
			printf("10 range");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model 1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf("\n30 comment Orthogonal array, no program\n");
		}'
		;;
	Ds)
		echo $M|awk '{ m=$1;
			printf("10 sphere");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2\n30 comment optimize type=d\n");
		}'
		;;
	Dc)
		echo $M|awk '{ m=$1;
			printf("10 range");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2\n30 comment optimize type=d\n");
		}'
		;;
	s3)
		echo $M|awk '{ m=$1;
			printf("10 sphere");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^3\n30 comment optimize type=i\n");
		}'
		;;
	c3)
		echo $M|awk '{ m=$1;
			printf("10 range");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^3\n30 comment optimize type=i\n");
		}'
		;;
	t)
		echo $M|awk '{ m=$1;
			printf("10 discrete -1 0 1");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 range");
			for(i=1; i<=m; i++)printf(" a%d'\''",i);
			printf("\n30 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2");
			printf("\n40 comment optimize type=i\n");
		}'
		;;
	Dt)
		echo $M|awk '{ m=$1;
			printf("10 discrete -1 0 1");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2");
			printf("\n30 comment optimize type=d\n");
		}'
		;;
	M)
		echo $M|awk '{ m=$1+1;
			printf("10 range 0 1");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2");
			printf("\n30 constraint ");
			printf("a1"); for(i=2; i<=m; i++)printf("+a%d",i);
			printf("=1");
			printf("\n40 comment optimize type=i\n");
		}'
		;;
	Lm)
		echo $M|awk '{ m=$1+1;
			printf("10 range 0 1");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model 1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf("\n30 constraint ");
			printf("a1"); for(i=2; i<=m; i++)printf("+a%d",i);
			printf("=1");
			printf("\n40 comment optimize type=i\n");
			printf("50 comment Optimum just cycles vertices.\n");
		}'
		;;
	Lmj)
		echo $M|awk '{ m=$1+1;
			printf("10 range 0 1");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model 1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf("\n30 constraint ");
			printf("a1"); for(i=2; i<=m; i++)printf("+a%d",i);
			printf("=1");
			printf("\n40 comment optimize type=j\n");
		}'
		;;
	ic)
		echo $M|awk '{ m=$1;
			printf("10 range");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2");
			for(i=1; i<=m; i++)printf("-a%d^2",i);
			printf("\n30 comment optimize type=i\n");
		}'
		;;
	is)
		echo $M|awk '{ m=$1;
			printf("10 sphere");
			for(i=1; i<=m; i++)printf(" a%d",i);
			printf("\n20 model (1");
			for(i=1; i<=m; i++)printf("+a%d",i);
			printf(")^2");
			for(i=1; i<=m; i++)printf("-a%d^2",i);
			printf("\n30 comment optimize type=i\n");
		}'
		;;
	*)
		echo no script for $1 >&2
		;;
	esac
}

case "$1" in
*.*)
	generate $1
	;;
codelib)
	rm -f codelibprog.a
	for i in `ar t codelib.a|awk '{split($1,a,"."); print a[1] "." a[2]}'|sort -t. +0 -1 +1n|uniq`
		do
		generate $i > $i
		ar q codelibprog.a $i
		rm -f $i
	done
	;;
*)
	echo $0 codelib >&2
	echo or >&2
	echo $0 prefix.dimension >&2
	;;
esac

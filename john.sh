# construct gosset program for incomplete block design given v, k, r
# john.sh 4 2 2   eg.
# no design is done (d n=0 line) but could be changed
# Optimal Incomplete Block Designs, John & Mitchell
# gosset isn't wildly successful in finding these.
dir=john
v=$1
k=$2
r=$3
if test -z "$r"
	then echo need v k r >&2
	exit 1
fi
runs=`expr $v \* $r`
b=`expr $runs / $k`
echo v=$v k=$k r=$r b=$b runs=$runs >&2
	if test `expr $v \* $r` -ne $runs
		then echo bad parameters >&2
		exit 1
	fi
	if test `expr $b \* $k` -ne $runs
		then echo bad parameters >&2
		exit 1
	fi
	M=`expr $v - 1`
	echo cd $dir
	echo cflags none
	echo $v|awk '{m=$1;
		printf("10 range 0 1 a1\n");
		printf("20 discrete 0 1");
		for(i=2; i<=m; i++)printf(" a%d",i); printf("\n");
		printf("30 constraint a1");
		for(i=2; i<=m; i++)printf("+a%d",i); printf("=1\n");
		printf("40 model a1");
		for(i=2; i<=m; i++)printf("+a%d",i);
		printf("-1\n");
	}'
	echo "50 comment v=$v k=$k r=$r b=$b runs=$runs"
	echo "60 misc K=$k"
	echo "70 cmatrix double cmatrix(i,j,n) {"
	echo "80 cmatrix	if(i==j)return 1-1.0/K;"
	echo "90 cmatrix	if(i/K==j/K)return -1.0/K;"
	echo "100 cmatrix	return 0;"
	echo "110 cmatrix }"
	echo c
	echo m n=0
	echo wait
	echo "!if test ! -x ../xmixmom; then cc ../xmixmom.c -lm -o ../xmixmom;fi; ../xmixmom `expr $v - 1` l > moments.h"
	echo design runs=$runs type=d processors=8 n=0
	echo wait

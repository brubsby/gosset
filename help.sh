D=`dirname $0`
if [ "$#" -eq 0 -o "$#" -gt 1 ]
then
word="help"
else
word=$1
fi

if  grep "^HEADER $word\$" $D/help.file >/dev/null
then
:
else
word="help"
fi

sed -n "/^HEADER $word\$/,/^TAIL/p" $D/help.file|sed -e 1d -e '$d'

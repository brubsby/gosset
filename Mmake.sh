cc stripdef.c
rm -f M*.c
a.out `grep '^M.*c$' files|sed /M/s///` > Mmaindef.h

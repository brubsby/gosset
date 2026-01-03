# print improvements from gosset output (batch jobs)
# libchange.sh < nohup.out
#	looks for best has line, and saved has, and prints if better
awk '
/best has/{
	split($0,a,"=");
	newv=a[2];
}
/saved has/{
	split($4,b,"=");
	split($1,a,"/");
	if(b[2]>newv) {
		printf("%14s new= %15.12f old=%15.12f %15.12f\n",
			a[2],newv,b[2],b[2]-newv);
	}
}'

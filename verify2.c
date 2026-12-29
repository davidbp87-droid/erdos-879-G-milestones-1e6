/* Second implementation (C): independently re-checks dual inequalities
   and primal/dual sums from certs/*.json (simple field extraction).
   Usage: ./verify2 certs/cert-N.json ...  (delta/matching parsed by scanning) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static char *readfile(const char*p){FILE*f=fopen(p,"rb");if(!f){perror(p);exit(1);}fseek(f,0,SEEK_END);long L=ftell(f);fseek(f,0,SEEK_SET);char*b=malloc(L+1);if(fread(b,1,L,f)!=(size_t)L)exit(1);b[L]=0;fclose(f);return b;}
static long long getll(const char*s,const char*key){const char*p=strstr(s,key);if(!p){fprintf(stderr,"missing %s\n",key);exit(1);}return strtoll(p+strlen(key),NULL,10);}
int main(int argc,char**argv){
 for(int ai=1;ai<argc;ai++){
  char*s=readfile(argv[ai]);
  long long n=getll(s,"\"n\": "), G=getll(s,"\"G\": ");
  char*is_p=malloc(n+1); memset(is_p,1,n+1); is_p[0]=is_p[1]=0;
  for(long long i=2;i*i<=n;i++) if(is_p[i]) for(long long j=i*i;j<=n;j+=i) is_p[j]=0;
  long long *u=calloc(n+1,sizeof(long long));
  for(long long p=2;p<=n;p++) if(is_p[p]){ long long v=p; while(v*p<=n)v*=p; u[p]=v; }
  /* delta object */
  char*d=strstr(s,"\"delta\": {"); if(!d){fprintf(stderr,"no delta\n");return 1;} d+=10;
  while(*d && *d!='}'){
    while(*d==' '||*d==','||*d=='"') d++;
    if(*d=='}') break;
    long long p=strtoll(d,&d,10);
    while(*d=='"'||*d==':'||*d==' ') d++;
    long long v=strtoll(d,&d,10);
    if(p<2||p>n||!is_p[p]){fprintf(stderr,"bad delta prime %lld\n",p);return 1;}
    u[p]+=v;
  }
  long long sum=1; for(long long p=2;p<=n;p++) if(is_p[p]) sum+=u[p];
  if(sum!=G){printf("%lld FAIL dual sum %lld != %lld\n",n,sum,G);return 1;}
  long long *S=calloc(n+1,sizeof(long long));
  unsigned char *om=calloc(n+1,1),*sm=calloc(n+1,1);
  long long sq=(long long)sqrt((double)n);
  for(long long p=2;p<=n;p++) if(is_p[p])
    for(long long m=p;m<=n;m+=p){ S[m]+=u[p]; om[m]++; if(p<=sq) sm[m]++; }
  for(long long m=2;m<=n;m++){
    if(S[m]<m){printf("%lld FAIL m=%lld %lld<%lld\n",n,m,S[m],m);return 1;}
    if(S[m]==m && (om[m]>=3||sm[m]>=2)){printf("%lld FAIL strict m=%lld\n",n,m);return 1;}
  }
  printf("%lld %lld PASS (C dual check)\n",n,G);
  free(s);free(is_p);free(u);free(S);free(om);free(sm);
 }
 return 0;
}

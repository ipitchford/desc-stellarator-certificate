// Dyadic interval arithmetic. Only sqrt seed and optional timing are floating point.
// All divisions use outward integer rounding. Compile as specified, without NDEBUG.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <vector>
#include <bit>
#include <climits>
#include <thread>
#ifdef NDEBUG
#error Assertions are required
#endif
using namespace std;
using Z=int64_t; using Wide=__int128_t;
constexpr Z Q=Z(1)<<50;
struct I{Z a,b;};
I pt(Z i){return {i*Q,i*Q};}
I operator+(I x,I y){return {x.a+y.a,x.b+y.b};}
I operator-(I x){return {-x.b,-x.a};}
I operator-(I x,I y){return x+(-y);}
I operator*(Z k,I x){assert(k>=0);return {k*x.a,k*x.b};}
Z narrow(Wide x){assert(x>=INT64_MIN && x<=INT64_MAX);return (Z)x;}
I operator*(I x,I y){
 Wide a=Wide(x.a)*y.a,b=Wide(x.b)*y.a,c=Wide(x.a)*y.b,d=Wide(x.b)*y.b;
 return {narrow(min(min(a,b),min(c,d))>>50),narrow(-((-max(max(a,b),max(c,d)))>>50))};
}
Z floorq(Wide x,Z y){assert(y>0);return narrow(x/y-(x%y<0));}
I operator/(I x,I y){
 assert(y.a>0);
 return {floorq(Wide(x.a)*Q,x.a>0?y.b:y.a),-floorq(-Wide(x.b)*Q,x.b>0?y.a:y.b)};
}
Z seed(Z x){assert(x>0); Z y=Z(sqrt(double(x)*Q));assert(y>0);
 Wide t=Wide(x)*Q;
 while(Wide(y)*y>t)--y;
 while(Wide(y+1)*(y+1)<=t)++y;
 assert(Wide(y)*y<=t && Wide(y+1)*(y+1)>t);return y;
}
I root(I x){return {seed(x.a),seed(x.b)+1};}
Z mag(I x){return max(-x.a,x.b);}
I half(I x){return {x.a>>1,-((-x.b)>>1)};}
I f[20],M,e;
void trig(I x,I &s,I &c,bool hyp=false){
 assert(mag(x)<=Q);
 I t=x*x;
 if(!hyp)t=-t;
 s=f[19];c=f[18];
 for(int i=8;i>=0;--i){s=f[2*i+1]+t*s; c=f[2*i]+t*c;}
 s=x*s+I{-1,1}; c=c+I{-1,1};
}
using L11=array<I,11>;using L21=array<I,21>;using L41=array<I,41>;
array<array<array<L41,21>,11>,10> W;
struct Row {L11 pol; I k,cur,g,p;};
vector<Row> radial; vector<L21> thetaTable;vector<L41> vm;
Z na,nt,nv;
template<class T>void get(FILE *file,T &x){assert(fread(&x,sizeof(x),1,file)==1);}
static_assert(sizeof(I)==16 && endian::native==endian::little);
struct bounds {
 array<Z,23> x{};
 void add(int j,Z k){x[j]=max(x[j],k);}
 void merge(const bounds &b){for(int i=0;i<int(x.size());i++)add(i,b.x[i]);}
};
void run(int i,bounds &step){
 Row row=radial.at(i);
 I r=row.pol[1],k=row.k,g=row.g;
 assert(r.a>0);
 Wide lo=0,hi=0,ul=0,uu=0;
 array<array<L41,21>,10> b{};
 for(int h=0;h<10;++h)for(int u=0;u<11;u++)for(int m=0;m<21;m++)for(int n=0;n<41;n++){
  I a=W[h][u][m][n];
  if(a.a || a.b)b[h][m][n]=b[h][m][n]+a*row.pol[u];
 }
 for(int v=0;v<=nv/2;v++){
  int weight=(v==0 || v==nv/2)?1:2;
  array<L21,10> d{};
  for(int h=0;h<10;++h)for(int m=0;m<21;m++)for(int n=0;n<41;n++){
   I z=b[h][m][n]; if(z.a||z.b)d[h][m]=d[h][m]+z*vm[v][n];
  }
  for(int t=0;t<nt;++t){
   array<I,10> w{};
   for(int h=0;h<10;h++)for(int m=0;m<21;m++)w[h]=w[h]+d[h][m]*thetaTable[t][m];
   auto [R,z,A,B,C,D,E,F,Ldiv,Lp]=w;
   I J=R*(B*C-A*D), u=pt(1)+r*Ldiv, bth=r*(g-Lp);
   I square=R*R+e*vm[v][21], cross=e*vm[v][19];
   I norm=root(square*square+cross*cross);
   I kr=root(half(norm+square)),ki=half(cross/kr);
   I xi=R*kr-pt(3),nu=R*ki;
   I sx,cx,sh,ch,sy,cy;
   trig(xi,sx,cx);trig(nu,sh,ch,true);trig(-half(7*z),sy,cy);
   I X= -(cy*sx*ch-sy*cx*sh),Y=sy;
   // q*cos(xi+i nu) = a + i b
   I ar=cy*cx*ch+sy*sx*sh,ai=sy*cx*ch-cy*sx*sh;
   I Hr=half((ar*ki-ai*kr)/norm),Hp=half((ar*kr+ai*ki)/norm),Hz=2*X/pt(7);
   I dx=X+k*thetaTable[t][11],dy=Y-k*thetaTable[t][9];
   I er=M*(bth*C+u*E)-J*Hr, ez=M*(bth*D+u*F)-J*Hz, ep=M*u*R-J*Hp;
   I pe=row.p-(I{Q/2,Q/2}-pt(1)/pt(100)-X*X-Y*Y)*pt(2)/pt(49);
   I V=C*C+D*D;
   I integr=(bth*V+u*(C*E+D*F))/J;
   I U=V/J;
   lo+=weight*integr.a;hi+=weight*integr.b;
   ul+=weight*U.a;uu+=weight*U.b;
   step.add(0,mag(R-pt(2)));step.add(1,mag(R));
   step.add(2,mag(z));step.add(3,mag(A));step.add(4,mag(B));
   step.add(5,mag(C));step.add(6,mag(D));step.add(7,mag(E));step.add(8,mag(F));
   step.add(9,mag(r*Ldiv));step.add(10,mag(Lp));
   step.add(11,mag(J-pt(1)/pt(10)));step.add(12,mag(J));
   step.add(13,mag(dx));step.add(14,mag(dy)); step.add(15,mag(pe));
   step.add(16,mag(er));step.add(17,mag(ez));step.add(18,mag(ep));
   step.add(19,mag(xi));step.add(20,mag(nu));
  }
 }
 I mean={floorq(lo,nv*nt),-floorq(-hi,nv*nt)};
 I Umean={floorq(ul,nv*nt),-floorq(-uu,nv*nt)};
 step.add(21,mag(mean/r-row.cur));
 step.add(22,mag(Umean-pt(3)/pt(5)));
}
int main(int argc,char**argv){
 assert(argc==3); int threads=atoi(argv[2]);assert(threads>=1 && threads<=8);
 auto file=fopen(argv[1],"rb");assert(file);
 get(file,na);get(file,nt);get(file,nv);
 assert(na>0 && nt>0 && nv>0 && na<=4096 && nt<=4096 && nv<=4096 && !(na%4) && !(nt%2) && !(nv%2));
 get(file,M);get(file,e);get(file,f);get(file,W);
 thetaTable.resize(nt);vm.resize(nv/2+1);radial.resize(na/4);
 for(auto &x:thetaTable)get(file,x);
 for(auto &x:vm)get(file,x);
 for(auto &x:radial)get(file,x);
 assert(fgetc(file)==EOF && !ferror(file));fclose(file);
 vector<bounds> stats(na/4);
 vector<thread> workers;
 for(int j=0;j<threads;j++)workers.emplace_back([&,j](){
  for(int i=j;i<na/4;i+=threads)run(i,stats[i]);
 });
 for(auto &th:workers)th.join();
 bounds out;for(const auto &s:stats)out.merge(s);
 const char* tag[]={"R-2","R","Z","A","B","C","D","E","F","Lt","Lp","J-.1","J","dx","dy","mu_dp","er","ez","ep","xi","nu","iota_moment","U-.6"};
 printf("dimensions %lld %lld %lld\n",(long long)na,(long long)nt,(long long)nv);
 printf("common_denominator %lld\n",(long long)Q);
 for(int j=0;j<int(out.x.size());++j)printf("%s %lld\n",tag[j],(long long)out.x[j]);
}

#define main seedweave_main
#include "../mapper.cpp"
#undef main
#include <random>
int main(){std::mt19937 gen(13);for(int z=0;z<20000;++z){int m=1+gen()%200,n=1+gen()%350;std::string q(m,'A'),t(n,'A');for(auto&x:q)x="ACGT"[gen()%4];for(auto&x:t)x="ACGT"[gen()%4];if(z%2==0 && n>m){int off=gen()%(n-m);for(int i=0;i<m;++i)t[off+i]=q[i];for(int j=0;j<10;++j)t[gen()%n]="ACGT"[gen()%4];}MyersPattern p(q);auto a=p.search(t.data(),t.size());std::vector<int>d(m+1),e(m+1);std::iota(d.begin(),d.end(),0);int best=m+1,be=0;for(int j=0;j<n;++j){e[0]=0;for(int i=1;i<=m;++i)e[i]=std::min({e[i-1]+1,d[i]+1,d[i-1]+(q[i-1]!=t[j])});d.swap(e);if(d[m]<best){best=d[m];be=j+1;}}if(a.first!=best||a.second!=be){std::cerr<<"FAIL "<<m<<' '<<n<<' '<<a.first<<' '<<best<<' '<<a.second<<' '<<be<<'\n';return 1;}}std::cerr<<"20,000 Myers comparisons passed\n";}

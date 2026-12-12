#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <omp.h>
using namespace std;

static inline int base(char c) {
    switch(c) {case 'A':case 'a':return 0;case 'C':case 'c':return 1;
        case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}
}
static string revcomp(const string& s) {
    string r(s.size(),'N');
    for(size_t i=0;i<s.size();++i) {int b=base(s[s.size()-1-i]); if(b>=0)r[i]="TGCA"[b];}
    return r;
}
static double seconds() {return omp_get_wtime();}
struct Contig {string name; uint32_t start,end;};
struct Reference {
    string seq; vector<Contig> ctg;
    void read(const string& path) {
        ifstream f(path); if(!f)throw runtime_error("Cannot open reference");
        string line;
        while(getline(f,line)) {
            if(!line.empty() && line.back()=='\r')line.pop_back();
            if(line.empty())continue;
            if(line[0]=='>') {
                if(!ctg.empty()) {ctg.back().end=seq.size();seq.append(64,'N');}
                string name=line.substr(1);name=name.substr(0,name.find_first_of(" \t"));
                ctg.push_back({name,(uint32_t)seq.size(),0});
            } else {
                for(char c:line) if(c!=' ' && c!='\t')seq.push_back(base(c)<0?'N':"ACGT"[base(c)]);
            }
        }
        if(ctg.empty())throw runtime_error("Empty reference");
        ctg.back().end=seq.size();seq.append(64,'N');
        if(seq.size()>1000000000ULL)throw runtime_error("Reference exceeds 1 Gb coordinate limit");
    }
    int contig(int64_t p) const {
        auto i=upper_bound(ctg.begin(),ctg.end(),p,[](int64_t p,const Contig& c){return p<c.start;});
        if(i==ctg.begin())return -1;
        --i; if(p>=i->end)return -1;return int(i-ctg.begin());
    }
};
struct Range {uint32_t lo=0,hi=0;uint32_t size()const{return hi-lo;}};
struct Index {
    static constexpr unsigned P=22, SHIFT=32-P;
    vector<uint64_t> data; vector<uint32_t> prefix;
    const Reference* ref=nullptr;
    void build(const Reference& r,int nt) {
        ref=&r;double t=seconds();
        vector<vector<uint64_t>> pieces(nt);
        #pragma omp parallel num_threads(nt)
        {
            int id=omp_get_thread_num();
            size_t begin=r.seq.size()*id/nt,end=r.seq.size()*(id+1)/nt;
            auto& v=pieces[id];v.reserve(end-begin);
            uint32_t fw=0,rc=0;int valid=0;
            size_t s=begin>15?begin-15:0;
            for(size_t j=s;j<end;++j) {
                int b=base(r.seq[j]);
                if(b<0){valid=0;fw=rc=0;continue;}
                fw=(fw<<2)|b;rc=(rc>>2)|(uint32_t(3-b)<<30);++valid;
                if(valid>=16 && j>=begin) {
                    uint32_t key=min(fw,rc),pos=uint32_t(j-15)*2+(rc<fw);
                    v.push_back((uint64_t(key)<<32)|pos);
                }
            }
        }
        size_t n=0;for(auto&v:pieces)n+=v.size();data.resize(n);
        size_t off=0;for(auto&v:pieces){copy(v.begin(),v.end(),data.begin()+off);off+=v.size();vector<uint64_t>().swap(v);}
        vector<uint64_t> tmp(n);
        const unsigned bits=11,B=1<<bits;
        vector<array<size_t,B>> count(nt),offset(nt);
        for(unsigned shift=32;shift<64;shift+=bits) {
            unsigned mask=(shift==54)?1023:B-1;
            #pragma omp parallel num_threads(nt)
            {
                int id=omp_get_thread_num();auto& c=count[id];c.fill(0);
                size_t a=n*id/nt,b=n*(id+1)/nt;
                for(size_t i=a;i<b;++i)++c[(data[i]>>shift)&mask];
            }
            size_t sum=0;
            for(unsigned b=0;b<=mask;++b)for(int id=0;id<nt;++id){offset[id][b]=sum;sum+=count[id][b];}
            #pragma omp parallel num_threads(nt)
            {
                int id=omp_get_thread_num();auto o=offset[id];
                size_t a=n*id/nt,b=n*(id+1)/nt;
                for(size_t i=a;i<b;++i){uint64_t x=data[i];tmp[o[(x>>shift)&mask]++]=x;}
            }
            data.swap(tmp);
        }
        vector<uint64_t>().swap(tmp);
        prefix.resize((1u<<P)+1);
        size_t next=0;
        for(size_t i=0;i<n;++i){unsigned p=data[i]>>(32+SHIFT);while(next<=p)prefix[next++]=i;}
        while(next<prefix.size())prefix[next++]=n;
        cerr<<"index: "<<n<<" seeds, "<<seconds()-t<<" s\n";
    }
    inline Range lookup(uint32_t key) const {
        unsigned p=key>>SHIFT;uint32_t a=prefix[p],b=prefix[p+1],e=b;
        uint64_t low=uint64_t(key)<<32;
        while(a<b){uint32_t m=a+(b-a)/2;if(data[m]<low)a=m+1;else b=m;}
        if(a==e || uint32_t(data[a]>>32)!=key)return {};
        uint32_t begin=a;
        if(e-a<=8){while(a<e && uint32_t(data[a]>>32)==key)++a;return {begin,a};}
        if(uint32_t(data[a+1]>>32)!=key)return {begin,begin+1};
        b=e;uint64_t upper=low|0xffffffffULL;
        while(a<b){uint32_t m=a+(b-a)/2;if(data[m]<=upper)a=m+1;else b=m;}
        return {begin,a};
    }
};
struct Seed {int q;uint32_t key;bool rev;Range range;};
static vector<Seed> seeds(const string& s,const Index& idx,int step) {
    vector<Seed> out;out.reserve(s.size()/step+1);uint32_t fw=0,rc=0;int valid=0;
    for(int j=0;j<(int)s.size();++j){int b=base(s[j]);if(b<0){valid=0;fw=rc=0;continue;}
        fw=(fw<<2)|b;rc=(rc>>2)|(uint32_t(3-b)<<30);++valid;
        int q=j-15;
        if(valid>=16 && (q%step==0 || j==(int)s.size()-1)){
            uint32_t key=min(fw,rc);Range rg=idx.lookup(key);if(rg.size())out.push_back({q,key,rc<fw,rg});
        }
    }
    return out;
}
struct Hit {uint64_t key;uint64_t bits;int q;int rarity;};
struct Candidate {
    int64_t pos=0;int cid=-1;bool rev=false;int vote=0,err=9999,end=0,ungap=9999;
    int qmin=0,qmax=0;double cost=9999;string cigar;bool aligned=false;
};
static vector<Candidate> cluster_short_hits(vector<Hit>& hits,const Index&idx) {
    sort(hits.begin(),hits.end(),[](const Hit&a,const Hit&b){return a.key<b.key;});
    vector<Candidate> c;
    for(size_t i=0;i<hits.size();){size_t j=i+1;uint64_t bits=hits[i].bits;int qmin=hits[i].q,qmax=qmin,rare=hits[i].rarity;
        while(j<hits.size() && (hits[j].key>>32)==(hits[i].key>>32) && hits[j].key-hits[i].key<=10){
            if(!(bits&hits[j].bits))rare+=hits[j].rarity;
            bits|=hits[j].bits;qmin=min(qmin,hits[j].q);qmax=max(qmax,hits[j].q);++j;
        }
        int64_t pos=int64_t(uint32_t(hits[i+(j-i)/2].key))-128;int cid=idx.ref->contig(pos+max(0,qmin));
        if(cid>=0){Candidate x;x.pos=max<int64_t>(idx.ref->ctg[cid].start,pos);x.cid=cid;x.rev=hits[i].key>>32;
            x.vote=__builtin_popcountll(bits)*4+(qmax-qmin)/8+rare;x.qmin=qmin;x.qmax=qmax+16;c.push_back(x);}
        i=j;
    }
    sort(c.begin(),c.end(),[](const Candidate&a,const Candidate&b){return a.vote!=b.vote?a.vote>b.vote:a.pos<b.pos;});
    if(c.size()>96)c.resize(96);
    return c;
}
static vector<Candidate> dense16_candidates(const string& s,const Index& idx) {
    auto ss=seeds(s,idx,4);
    stable_sort(ss.begin(),ss.end(),[](const Seed&a,const Seed&b){return a.range.size()<b.range.size();});
    vector<Hit> hits;hits.reserve(1024);int used=0;
    for(const auto&sd:ss){
        unsigned freq=sd.range.size();if(freq>768)continue;
        if(hits.size()+freq>10000)continue;
        int rarity=freq==1?4:freq<=4?2:0;
        uint64_t bit=1ULL<<min(used,63);++used;
        for(uint32_t i=sd.range.lo;i<sd.range.hi;++i){uint32_t v=idx.data[i];int p=v>>1;
            bool rev=(v&1)^sd.rev;int q=rev?(int)s.size()-16-sd.q:sd.q;
            int64_t d=int64_t(p)-q;if(d < -128)continue;
            hits.push_back({(uint64_t(rev)<<32)|uint32_t(d+128),bit,q,rarity});
        }
    }
    return cluster_short_hits(hits,idx);
}
static uint32_t reverse_word(uint32_t x) {
    x=((x&0x33333333u)<<2)|((x>>2)&0x33333333u);
    x=((x&0x0f0f0f0fu)<<4)|((x>>4)&0x0f0f0f0fu);
    x=((x&0x00ff00ffu)<<8)|((x>>8)&0x00ff00ffu);
    return ~((x<<16)|(x>>16));
}
static vector<Candidate> short_candidates(const string&s,const Index&idx) {
    auto c=dense16_candidates(s,idx);
    if(!c.empty() && c[0].vote>=20)return c;
    vector<Hit> hits;hits.reserve(2048);int used=0;
    uint32_t word=0;int valid=0;
    for(int j=0;j<(int)s.size();++j){int b=base(s[j]);if(b<0){word=0;valid=0;continue;}
        word=((word<<2)|b)&0x0fffffffu;++valid;int q=j-13;
        if(valid<14 || q%5)continue;
        array<Range,16> ranges;array<bool,16> reverses;unsigned total=0;
        for(unsigned tail=0;tail<16;++tail){uint32_t fw=(word<<4)|tail,rc=reverse_word(fw);
            ranges[tail]=idx.lookup(min(fw,rc));reverses[tail]=rc<fw;total+=ranges[tail].size();}
        if(total>1024 || hits.size()+total>12000)continue;
        uint64_t bit=1ULL<<min(63,used++);int rarity=total<=2?2:0;
        for(int tail=0;tail<16;++tail)for(uint32_t k=ranges[tail].lo;k<ranges[tail].hi;++k){uint32_t v=idx.data[k];bool rev=(v&1)^reverses[tail];
            int rp=(v>>1)+(rev?2:0),qp=rev?(int)s.size()-14-q:q;int64_t d=int64_t(rp)-qp;if(d < -128)continue;
            hits.push_back({(uint64_t(rev)<<32)|uint32_t(d+128),bit,qp,rarity});
        }
    }
    auto more=cluster_short_hits(hits,idx);
    for(auto&x:more){bool duplicate=false;for(auto&y:c)if(x.cid==y.cid&&x.rev==y.rev&&abs(x.pos-y.pos)<=10){y.vote=max(y.vote,x.vote);duplicate=true;break;}if(!duplicate)c.push_back(x);}
    sort(c.begin(),c.end(),[](const Candidate&a,const Candidate&b){return a.vote!=b.vote?a.vote>b.vote:a.pos<b.pos;});if(c.size()>96)c.resize(96);
    return c;
}
struct MyersPattern {
    int m=0,nw=0;vector<array<uint64_t,4>> eq;
    explicit MyersPattern(const string& q):m(q.size()),nw((m+63)/64),eq(nw) {
        for(auto&a:eq)a.fill(0);
        for(int i=0;i<m;++i){int b=base(q[i]);if(b>=0)eq[i>>6][b]|=1ULL<<(i&63);}
    }
    pair<int,int> search(const char* t,int n,int min_end=0) const {
        // Myers' bit-vector recurrence, extended across 64-bit words. A zero
        // at the shifted low boundary makes reference prefixes free.
        vector<uint64_t> pv(nw,~0ULL),mv(nw,0);int score=m,best=m+1,bestend=0;
        const uint64_t top=1ULL<<((m-1)&63);
        for(int j=0;j<n;++j){int b=base(t[j]);uint64_t addcarry=0,pc=0,mc=0;
            for(int k=0;k<nw;++k){uint64_t e=b>=0?eq[k][b]:0,p=pv[k],v=mv[k];
                uint64_t x=e&p;unsigned __int128 sum=(unsigned __int128)x+p+addcarry;
                addcarry=uint64_t(sum>>64);uint64_t h=(uint64_t(sum)^p)|e;
                uint64_t ph=v|~(h|p),mh=p&h;
                if(k==nw-1){score+=(ph&top)!=0;score-=(mh&top)!=0;}
                uint64_t np=ph>>63,nm=mh>>63;ph=(ph<<1)|pc;mh=(mh<<1)|mc;pc=np;mc=nm;
                pv[k]=mh|~((e|v)|ph);mv[k]=ph&(e|v);
            }
            if(j+1>=min_end && score<best){best=score;bestend=j+1;}
        }
        return {best,bestend};
    }
};
static int mismatches(const string& q,const Reference&r,int64_t p,int cid,int stop=100000) {
    if(p<r.ctg[cid].start || p+(int)q.size()>r.ctg[cid].end)return 9999;
    int e=0;for(int i=0;i<(int)q.size();++i){e+=q[i]!=r.seq[p+i] || q[i]=='N';if(e>stop)break;}return e;
}
static void align_candidate(Candidate& c,const string& q,const Reference&r,const MyersPattern& pat) {
    if(c.aligned)return;c.aligned=true;
    int m=q.size();int ug=mismatches(q,r,c.pos,c.cid);c.ungap=ug;
    if(ug<=1){c.err=ug;c.end=c.pos+m;c.cigar=to_string(m)+"M";return;}
    int margin=max(12,m/10);int st=max<int64_t>(r.ctg[c.cid].start,c.pos-margin);
    int en=min<int64_t>(r.ctg[c.cid].end,c.pos+m+margin);
    auto z=pat.search(r.seq.data()+st,en-st,max(1,m-margin));
    c.err=z.first;c.end=st+z.second;
    if(ug==c.err){c.end=c.pos+m;c.cigar=to_string(m)+"M";return;}
    for(int d=-3;d<=3;++d)if(d && mismatches(q,r,c.pos+d,c.cid,c.err)==c.err){c.pos+=d;c.end=c.pos+m;c.cigar=to_string(m)+"M";return;}
}
static string ops_cigar(const vector<char>& ops) {
    string s;if(ops.empty())return "*";int n=1;
    for(size_t i=1;i<=ops.size();++i){if(i<ops.size()&&ops[i]==ops[i-1])++n;else{s+=to_string(n);s+=ops[i-1];n=1;}}
    return s;
}
static void traceback(Candidate& c,const string& q,const Reference&r) {
    if(!c.cigar.empty())return;
    int m=q.size(),margin=max(16,min(64,c.err+8)),w=margin*2+1;
    int st=max<int64_t>(r.ctg[c.cid].start,c.pos-margin);
    int en=min<int64_t>(r.ctg[c.cid].end,st+m+w-1);
    const int INF=100000;vector<int> prev(w+1,0),cur(w+1,INF);prev[w]=INF;
    vector<uint8_t> trace(size_t(m+1)*w,0);
    for(int i=1;i<=m;++i){for(int k=0;k<w;++k){int j=i+k;
            if(st+j>en){cur[k]=INF;continue;}
            int d=prev[k]+(q[i-1]!=r.seq[st+j-1] || q[i-1]=='N');
            int u=prev[k+1]+1,l=k?cur[k-1]+1:INF;uint8_t op=0;
            if(u<d){d=u;op=1;}if(l<d){d=l;op=2;}cur[k]=d;trace[size_t(i)*w+k]=op;
        }prev.swap(cur);cur[w]=INF;
    }
    int k=min_element(prev.begin(),prev.begin()+w)-prev.begin();c.err=prev[k];int i=m,j=i+k;c.end=st+j;
    vector<char> ops;ops.reserve(m+margin);
    while(i>0){uint8_t op=trace[size_t(i)*w+k];if(op==0){ops.push_back('M');--i;--j;}
        else if(op==1){ops.push_back('I');--i;++k;}else{ops.push_back('D');--j;--k;}
        if(k<0 || k>=w){int span=min<int64_t>(m,r.ctg[c.cid].end-c.pos);c.cigar=to_string(span)+"M";if(span<m)c.cigar+=to_string(m-span)+"S";c.end=c.pos+span;return;}
    }
    c.pos=st+j;reverse(ops.begin(),ops.end());c.cigar=ops_cigar(ops);
}
static double mismatch_cost(char qc) {
    static const array<double,128> weights=[](){array<double,128>a{};
        for(int i=0;i<128;++i){double p=0.005+0.995*pow(10.0,-max(0,i-33)/10.0);p=min(.74,p);a[i]=max(.15,log(3*(1-p)/p)/6.35);}return a;}();
    return weights[min(127,int((unsigned char)qc))];
}
static void refine_costs(vector<Candidate>& v,const string& forward,const string& reverse,
                         const string& quality,const Reference&r) {
    if(v.empty())return;int besterr=9999;for(auto&c:v){besterr=min(besterr,c.err);c.cost=c.err;}
    if(v.size()<2)return;
    string qr(quality.rbegin(),quality.rend());
    for(auto&c:v){if(c.err>besterr+6)continue;const string&q=c.rev?reverse:forward;const string&qual=c.rev?qr:quality;
        traceback(c,q,r);int qp=0,rp=c.pos,n=0;double cost=0;
        for(char ch:c.cigar){if(ch>='0'&&ch<='9'){n=n*10+ch-'0';continue;}
            if(ch=='M'){for(int j=0;j<n;++j)if(q[qp+j]!=r.seq[rp+j]||q[qp+j]=='N')cost+=mismatch_cost(qual[qp+j]);qp+=n;rp+=n;}
            else if(ch=='S'){cost+=n*.8;qp+=n;}else if(ch=='I'){cost+=1.4+.35*(n-1);qp+=n;}else if(ch=='D'){cost+=1.4+.35*(n-1);rp+=n;}
            n=0;
        }c.cost=cost;
    }
}
struct Library {double mean=350,sd=90;bool learned=false;};
static bool concordant(const Candidate&a,const Candidate&b,int l1,int l2,const Library& lib,int* length=nullptr) {
    if(a.cid!=b.cid || a.rev==b.rev)return false;
    int left=a.rev?b.pos:a.pos,right=a.rev?a.pos:b.pos;
    int span=right+(a.rev?l1:l2)-left;
    if(length)*length=span;
    return right>=left-20 && span>=max(l1,l2)-20 && span<max(1000.0,lib.mean+6*lib.sd);
}
static double prior(int length,const Library& lib) {
    double z=(length-lib.mean)/lib.sd;return min(6.0,0.10*z*z);
}
static bool unique31_at(const string&q,int qp,const Index&idx) {
    Range best;int offset=0;bool qrev=false,pal=false;unsigned count=~0u;
    for(int off : {0,15,8}) {
        uint32_t fw=0,rc=0;for(int k=0;k<16;++k){int b=base(q[qp+off+k]);if(b<0)return false;fw=(fw<<2)|b;rc=(rc>>2)|(uint32_t(3-b)<<30);}
        auto rg=idx.lookup(min(fw,rc));if(rg.size()<count){count=rg.size();best=rg;offset=off;qrev=rc<fw;pal=rc==fw;}
        if(count<=2)break;
    }
    if(!count || count>50000)return false;
    int copies=0;
    for(uint32_t i=best.lo;i<best.hi && copies<2;++i){uint32_t v=idx.data[i];int p=v>>1;bool rev=(v&1)^qrev;
        if(!rev||pal){int start=p-offset;if(start>=0 && start+31<=(int)idx.ref->seq.size() && idx.ref->seq.compare(start,31,q,qp,31)==0)++copies;}
        if((rev||pal)&&copies<2){int start=p-(15-offset);if(start<0||start+31>(int)idx.ref->seq.size())continue;
            bool equal=true;for(int k=0;k<31;++k){int b=base(idx.ref->seq[start+30-k]);if(b<0||"TGCA"[b]!=q[qp+k]){equal=false;break;}}if(equal)++copies;}
    }
    return copies==1;
}
static bool unique31(const string& q,const Candidate& c,const Index&idx) {
    if(q.size()<31)return false;
    int qp=0,rp=c.pos,n=0,run=0;
    for(char op:c.cigar){if(op>='0'&&op<='9'){n=10*n+op-'0';continue;}
        if(op=='M'||op=='='||op=='X'){
            for(int j=0;j<n;++j){if(q[qp]==idx.ref->seq[rp] && q[qp]!='N')++run;else run=0;
                if(run>=31 && unique31_at(q,qp-30,idx))return true;
                ++qp;++rp;
            }
        }else{run=0;if(op=='I'||op=='S')qp+=n;else if(op=='D'||op=='N')rp+=n;}
        n=0;
    }
    return false;
}
struct Read {string name,seq,qual;};
struct PairResult {Candidate a,b;bool mapped1=false,mapped2=false,proper=false;int mq1=0,mq2=0,frag=0;};
static vector<Candidate> score_candidates(vector<Candidate> c,const vector<Candidate>& mate,const string&q,const string&rc,const Reference&r,const Library&lib,int mlen) {
    vector<pair<int,int>> rank;rank.reserve(c.size());
    for(int i=0;i<(int)c.size();++i){int bonus=0;for(int j=0;j<(int)mate.size();++j){if(concordant(c[i],mate[j],q.size(),mlen,lib))bonus=max(bonus,min(80,mate[j].vote));}rank.push_back({c[i].vote+bonus,i});}
    stable_sort(rank.begin(),rank.end(),greater<pair<int,int>>());
    MyersPattern fp(q),rp(rc);vector<Candidate> out;int cap=24;
    for(int k=0;k<min(cap,(int)rank.size());++k){Candidate x=c[rank[k].second];align_candidate(x,x.rev?rc:q,r,x.rev?rp:fp);x.cost=x.err;out.push_back(move(x));}
    sort(out.begin(),out.end(),[](const Candidate&a,const Candidate&b){return a.err!=b.err?a.err<b.err:a.vote>b.vote;});
    return out;
}
static bool rescue(vector<Candidate>& out,const Candidate& anchor,const string&q,const string&rc,const Reference&r,const Library&lib) {
    bool rev=!anchor.rev;const string&s=rev?rc:q;int m=s.size();const auto&ct=r.ctg[anchor.cid];
    int low,high;int radius=max(220,int(lib.sd*4));
    if(rev){low=anchor.pos+int(lib.mean)-m-radius;high=anchor.pos+int(lib.mean)+radius;}
    else{low=anchor.pos+m-int(lib.mean)-radius;high=anchor.pos+m-int(lib.mean)+radius+m;}
    low=max<int>(ct.start,low);high=min<int>(ct.end,high);if(high-low<m/2)return false;
    MyersPattern pat(s);auto z=pat.search(r.seq.data()+low,high-low,m/2);
    if(z.first>max(12,int(m*0.18)))return false;
    Candidate x;x.cid=anchor.cid;x.rev=rev;x.end=low+z.second;x.pos=max(low,x.end-m);x.err=z.first;x.aligned=true;x.vote=0;
    for(const auto&a:out)if(a.cid==x.cid&&a.rev==x.rev&&abs(a.end-x.end)<12)return false;
    traceback(x,s,r);x.cost=x.err;out.push_back(move(x));return true;
}
static PairResult map_pair(const Read&r1,const Read&r2,const Index&idx,const Library&lib) {
    PairResult result;string rc1=revcomp(r1.seq),rc2=revcomp(r2.seq);
    auto c1=short_candidates(r1.seq,idx),c2=short_candidates(r2.seq,idx);
    auto a=score_candidates(c1,c2,r1.seq,rc1,*idx.ref,lib,r2.seq.size());
    auto b=score_candidates(c2,c1,r2.seq,rc2,*idx.ref,lib,r1.seq.size());
    int n1=r1.seq.size(),n2=r2.seq.size();
    bool goodpair=false;
    for(int i=0;i<min(3,(int)a.size());++i)for(int j=0;j<min(3,(int)b.size());++j)
        if(a[i].err<=n1/10 && b[j].err<=n2/10 && concordant(a[i],b[j],n1,n2,lib))goodpair=true;
    if(!goodpair){
        for(int i=0;i<min(2,(int)a.size());++i)if(a[i].err<=n1/8)rescue(b,a[i],r2.seq,rc2,*idx.ref,lib);
        for(int j=0;j<min(2,(int)b.size());++j)if(b[j].err<=n2/8)rescue(a,b[j],r1.seq,rc1,*idx.ref,lib);
    }
    refine_costs(a,r1.seq,rc1,r1.qual,*idx.ref);refine_costs(b,r2.seq,rc2,r2.qual,*idx.ref);
    sort(a.begin(),a.end(),[](const Candidate&a,const Candidate&b){return a.cost<b.cost;});
    sort(b.begin(),b.end(),[](const Candidate&a,const Candidate&b){return a.cost<b.cost;});
    int ia=-1,ib=-1;double best=1e9;int span=0;
    for(int i=0;i<(int)a.size();++i)for(int j=0;j<(int)b.size();++j){int frag;
        if(!concordant(a[i],b[j],n1,n2,lib,&frag))continue;
        double cost=a[i].cost+b[j].cost+prior(frag,lib);
        if(cost<best){best=cost;ia=i;ib=j;span=frag;}
    }
    if(ia>=0 && best<=a[0].cost+b[0].cost+10 && a[ia].err<=max(15,n1/4)&&b[ib].err<=max(15,n2/4)){
        double alt1=1e9,alt2=1e9;
        for(int i=0;i<(int)a.size();++i)for(int j=0;j<(int)b.size();++j){int frag;if(!concordant(a[i],b[j],n1,n2,lib,&frag))continue;
            double cost=a[i].cost+b[j].cost+prior(frag,lib);
            if(a[i].rev!=a[ia].rev||a[i].cid!=a[ia].cid||abs(a[i].pos-a[ia].pos)>20)alt1=min(alt1,cost);
            if(b[j].rev!=b[ib].rev||b[j].cid!=b[ib].cid||abs(b[j].pos-b[ib].pos)>20)alt2=min(alt2,cost);
        }
        for(const auto&x:a)if(x.cid!=a[ia].cid||x.rev!=a[ia].rev||abs(x.pos-a[ia].pos)>20)alt1=min(alt1,x.cost+b[0].cost+10.0);
        for(const auto&x:b)if(x.cid!=b[ib].cid||x.rev!=b[ib].rev||abs(x.pos-b[ib].pos)>20)alt2=min(alt2,x.cost+a[0].cost+10.0);
        result.a=a[ia];result.b=b[ib];result.mapped1=result.mapped2=result.proper=true;result.frag=span;
        result.mq1=int(max(0.0,min(60.0,(alt1-best)*20)));result.mq2=int(max(0.0,min(60.0,(alt2-best)*20)));
    }else{
        auto single=[](const vector<Candidate>&v,Candidate&c,bool&mapped,int&mq,int m){if(v.empty()||v[0].err>max(16,m/4))return;
            c=v[0];mapped=true;double next=m/3;for(size_t i=1;i<v.size();++i)if(v[i].cid!=c.cid||v[i].rev!=c.rev||abs(v[i].pos-c.pos)>20){next=v[i].cost;break;}mq=int(min(60.0,max(0.0,(next-c.cost)*20)));};
        single(a,result.a,result.mapped1,result.mq1,n1);single(b,result.b,result.mapped2,result.mq2,n2);
    }
    if(result.mapped1)traceback(result.a,result.a.rev?rc1:r1.seq,*idx.ref);
    if(result.mapped2)traceback(result.b,result.b.rev?rc2:r2.seq,*idx.ref);
    if(result.mapped1)result.mq1=min(result.mq1,max(0,60-4*max(0,result.a.err-n1/12)));
    if(result.mapped2)result.mq2=min(result.mq2,max(0,60-4*max(0,result.b.err-n2/12)));
    if(result.mq1>=20||result.mq2>=20){bool u1=result.mapped1&&unique31(result.a.rev?rc1:r1.seq,result.a,idx);
        bool u2=result.mapped2&&(!result.proper||!u1)&&unique31(result.b.rev?rc2:r2.seq,result.b,idx);
        if(result.proper){if(!u1&&!u2){result.mq1=min(19,result.mq1);result.mq2=min(19,result.mq2);}}
        else{if(!u1)result.mq1=min(19,result.mq1);if(!u2)result.mq2=min(19,result.mq2);}
    }
    return result;
}
static string sam_line(const Read&read,const Candidate&c,bool mapped,int mq,const Reference&r,int mate=0,const Candidate* other=nullptr,bool omapped=false,bool proper=false) {
    int flag=mate?(1|(mate==1?64:128)):0;
    if(!mapped)flag|=4;if(mapped&&c.rev)flag|=16;if(mate){if(!omapped)flag|=8;if(omapped&&other->rev)flag|=32;if(proper)flag|=2;}
    string name=read.name;
    if(mate&&name.size()>2&&name[name.size()-2]=='/'&&(name.back()=='1'||name.back()=='2'))name.resize(name.size()-2);
    string out=name+"\t"+to_string(flag)+"\t";
    if(mapped)out+=r.ctg[c.cid].name+"\t"+to_string(c.pos-r.ctg[c.cid].start+1)+"\t"+to_string(mq)+"\t"+c.cigar;
    else out+="*\t0\t0\t*";
    if(mate&&omapped){out+='\t';out+=(mapped&&c.cid==other->cid)?"=":r.ctg[other->cid].name;out+='\t';out+=to_string(other->pos-r.ctg[other->cid].start+1);
        int tlen=0;if(mapped&&c.cid==other->cid){tlen=max(c.end,other->end)-min<int64_t>(c.pos,other->pos);if(c.pos>other->pos)tlen=-tlen;}out+='\t';out+=to_string(tlen);
    }else out+="\t*\t0\t0";
    out+="\t*\t*\n";return out;
}
// Align an anchor-to-anchor interval. The endpoints are fixed. A moving
// diagonal band follows the length ratio; very large unsupported gaps receive
// an explicit coarse M/I/D bridge, keeping memory and run time bounded.
static void bridge(const string& q,int qa,int nq,const Reference&r,int ra,int nr,
                   vector<char>&ops,bool hifi) {
    if(nq<=0){ops.insert(ops.end(),max(0,nr),'D');return;}
    if(nr<=0){ops.insert(ops.end(),nq,'I');return;}
    if(nq==nr && q.compare(qa,nq,r.seq,ra,nr)==0){ops.insert(ops.end(),nq,'M');return;}
    int band=max(hifi?8:12,abs(nr-nq)+(hifi?8:16));
    if(nq>3000 || nr>3000 || (int64_t)nq*(2*band+1)>2000000 || band>512) {
        ops.insert(ops.end(),min(nq,nr),'M');
        ops.insert(ops.end(),max(0,nq-nr),'I');ops.insert(ops.end(),max(0,nr-nq),'D');return;
    }
    int w=band*2+3,inf=100000000;
    vector<int> prev(w,inf),cur(w,inf),low(nq+1),high(nq+1);
    vector<uint8_t> trace(size_t(nq+1)*w,0);
    for(int i=0;i<=nq;++i){int mid=int((int64_t)i*nr/nq);low[i]=max(0,mid-band);high[i]=min(nr,mid+band);}
    for(int j=low[0];j<=high[0];++j)prev[j-low[0]]=j;
    for(int i=1;i<=nq;++i){fill(cur.begin(),cur.end(),inf);int lo=low[i],hi=high[i],pl=low[i-1],ph=high[i-1];
        for(int j=lo;j<=hi;++j){int k=j-lo,best=inf;uint8_t op=0;
            if(j>0&&j-1>=pl&&j-1<=ph)best=prev[j-1-pl]+(q[qa+i-1]!=r.seq[ra+j-1]);
            int u=(j>=pl&&j<=ph)?prev[j-pl]+1:inf;
            int l=j>lo?cur[k-1]+1:inf;
            if(u<best){best=u;op=1;}if(l<best){best=l;op=2;}
            cur[k]=best;trace[size_t(i)*w+k]=op;
        }prev.swap(cur);
    }
    int i=nq,j=nr;vector<char> part;part.reserve(nq+nr);
    while(i>0&&j>0){if(j<low[i]||j>high[i])break;uint8_t op=trace[size_t(i)*w+j-low[i]];
        if(op==0){part.push_back('M');--i;--j;}else if(op==1){part.push_back('I');--i;}else{part.push_back('D');--j;}}
    while(i-->0)part.push_back('I');while(j-->0)part.push_back('D');
    ops.insert(ops.end(),part.rbegin(),part.rend());
}
struct LongHit {int r,q,cid;bool rev;int freq;};
static pair<Candidate,int> map_long(const Read&rd,const Index&idx,const string&tech) {
    int m=rd.seq.size();auto ss=seeds(rd.seq,idx,tech=="ont"?10:14);vector<LongHit> hits;hits.reserve(ss.size()*3);
    for(const auto&s:ss){if(s.range.size()>80)continue;
        for(uint32_t j=s.range.lo;j<s.range.hi;++j){uint32_t v=idx.data[j];int r=v>>1;bool rev=(v&1)^s.rev;int cid=idx.ref->contig(r);if(cid<0)continue;
            hits.push_back({r,rev?m-16-s.q:s.q,cid,rev,(int)s.range.size()});}
    }
    Candidate out;if(hits.empty())return {out,0};
    struct Bucket {int cid,rev,bin;double score;};
    vector<tuple<int,int,int,int>> bins;bins.reserve(hits.size());
    int width=max(500,m/30);
    for(int i=0;i<(int)hits.size();++i)bins.emplace_back(hits[i].cid,hits[i].rev,(hits[i].r-hits[i].q+100000)/width,i);
    sort(bins.begin(),bins.end());vector<Bucket> clusters;
    for(size_t i=0;i<bins.size();){size_t j=i;auto[cid,rev,bin,k]=bins[i];double s=0;while(j<bins.size()&&get<0>(bins[j])==cid&&get<1>(bins[j])==rev&&get<2>(bins[j])==bin){s+=1.0/sqrt(double(hits[get<3>(bins[j])].freq));++j;}
        clusters.push_back({cid,rev,bin,s});i=j;}
    sort(clusters.begin(),clusters.end(),[](const Bucket&a,const Bucket&b){return a.score>b.score;});if(clusters.size()>12)clusters.resize(12);
    double best=-1,second=0;vector<LongHit> bestchain;int bestcid=-1;bool bestrev=false;
    struct Locus {int cid,rev,start;double score;};vector<Locus> loci;
    int distinct=max(30,m/5),beststart=0;
    for(const auto&cl:clusters){vector<LongHit> h;int center=cl.bin*width-100000+width/2;
        for(const auto&x:hits)if(x.cid==cl.cid&&x.rev==cl.rev&&abs(x.r-x.q-center)<=width*2)h.push_back(x);
        sort(h.begin(),h.end(),[](const LongHit&a,const LongHit&b){return a.q!=b.q?a.q<b.q:a.r<b.r;});
        if(h.size()>60000)continue;
        vector<float> dp(h.size(),16);vector<int> back(h.size(),-1),first(h.size());iota(first.begin(),first.end(),0);
        for(int i=0;i<(int)h.size();++i){int checked=0;
            for(int j=i-1;j>=0&&checked<120;--j){int dq=h[i].q-h[j].q;if(dq==0)continue;if(dq>50000)break;++checked;int dr=h[i].r-h[j].r;
                if(dr<=0||abs(dr-dq)>max(100,int(dq*.18)))continue;
                float val=dp[j]+min(24,min(dq,dr))-0.12f*abs(dr-dq)-0.002f*max(dq,dr);
                if(val>dp[i]){dp[i]=val;back[i]=j;first[i]=first[j];}
            }
        }
        struct Endpoint {int id,start;double score;};vector<Endpoint> endpoints;
        for(int i=0;i<(int)h.size();++i){int fi=first[i],start=h[fi].r-h[fi].q,span=h[i].q-h[fi].q+16;
            double score=dp[i]*(0.3+0.7*double(span)/m);int duplicate=-1;
            for(int j=0;j<(int)endpoints.size();++j)if(abs(start-endpoints[j].start)<distinct){duplicate=j;break;}
            if(duplicate>=0){if(score<=endpoints[duplicate].score)continue;endpoints[duplicate]={i,start,score};}
            else endpoints.push_back({i,start,score});
            sort(endpoints.begin(),endpoints.end(),[](const Endpoint&a,const Endpoint&b){return a.score>b.score;});if(endpoints.size()>4)endpoints.resize(4);
        }
        for(const auto&e:endpoints){int duplicate=-1;for(int j=0;j<(int)loci.size();++j)
                if(loci[j].cid==cl.cid&&loci[j].rev==cl.rev&&abs(loci[j].start-e.start)<distinct){duplicate=j;break;}
            if(duplicate>=0){if(e.score<=loci[duplicate].score)continue;loci[duplicate]={cl.cid,cl.rev,e.start,e.score};}
            else loci.push_back({cl.cid,cl.rev,e.start,e.score});
            if(e.score>best){best=e.score;bestcid=cl.cid;bestrev=cl.rev;beststart=e.start;
                bestchain.clear();for(int i=e.id;i>=0;i=back[i])bestchain.push_back(h[i]);reverse(bestchain.begin(),bestchain.end());}
        }
    }
    for(const auto&l:loci)if(l.cid!=bestcid||l.rev!=bestrev||abs(l.start-beststart)>=distinct)second=max(second,l.score);
    if(bestchain.size()<3)return {out,0};
    auto&ct=idx.ref->ctg[bestcid];int start=bestchain.front().r-bestchain.front().q;int end=bestchain.back().r+(m-bestchain.back().q);
    start=max<int>(ct.start,start);end=min<int>(ct.end,end);if(end<=start)return {out,0};
    out.cid=bestcid;out.rev=bestrev;out.pos=start;out.end=end;out.err=0;out.aligned=true;
    string oriented=bestrev?revcomp(rd.seq):rd.seq;
    vector<LongHit> anchors;
    for(const auto&h:bestchain)if(anchors.empty()||(h.q>=anchors.back().q+16&&h.r>=anchors.back().r+16))anchors.push_back(h);
    vector<char> ops;ops.reserve(m+1000);int qp=0,rp=start;
    for(const auto&h:anchors){
        bridge(oriented,qp,h.q-qp,*idx.ref,rp,h.r-rp,ops,tech=="hifi");
        ops.insert(ops.end(),16,'M');qp=h.q+16;rp=h.r+16;
    }
    bridge(oriented,qp,m-qp,*idx.ref,rp,end-rp,ops,tech=="hifi");out.cigar=ops_cigar(ops);
    double cover=double(bestchain.back().q-bestchain.front().q+16)/m;
    int mq=min(60,int(60*(best-second)/max(1.0,best)*min(1.0,cover*1.5)));
    if(bestchain.size()<6||cover<0.35)mq=min(mq,10);
    return {out,max(0,mq)};
}
static vector<string> split(const string&s) {vector<string>v;size_t p=0;while(true){size_t q=s.find('\t',p);v.push_back(s.substr(p,q-p));if(q==string::npos)break;p=q+1;}return v;}
int main(int argc,char**argv) {
    try{
        if(argc!=5){cerr<<"usage: seedweave ref.fa tech out.sam threads\n";return 2;}
        ios::sync_with_stdio(false);cin.tie(nullptr);int nt=max(1,atoi(argv[4]));omp_set_num_threads(nt);
        string tech=argv[2];Reference ref;ref.read(argv[1]);Index idx;idx.build(ref,nt);
        ofstream out(argv[3]);if(!out)throw runtime_error("Cannot create SAM output");
        out<<"@HD\tVN:1.6\tSO:unsorted\n";for(auto&c:ref.ctg)out<<"@SQ\tSN:"<<c.name<<"\tLN:"<<c.end-c.start<<'\n';
        out<<"@PG\tID:seedweave\tPN:Seedweave\tVN:0.1.0\n";
        Library lib;uint64_t count=0;double t=seconds();
        while(true){vector<pair<Read,Read>> batch;string line;int batchsize=tech=="illumina"?4096:64;
            while((int)batch.size()<batchsize&&getline(cin,line)){auto f=split(line);if(tech=="illumina"){if(f.size()!=6)throw runtime_error("Bad paired input stream");batch.push_back({{move(f[0]),move(f[1]),move(f[2])},{move(f[3]),move(f[4]),move(f[5])}});}
                else{if(f.size()!=3)throw runtime_error("Bad long-read input stream");batch.push_back({{move(f[0]),move(f[1]),move(f[2])},{}});}}
            if(batch.empty())break;
            vector<string> lines(batch.size());vector<int> sizes(batch.size(),0);
            #pragma omp parallel for schedule(dynamic,16) num_threads(nt)
            for(size_t i=0;i<batch.size();++i){auto&[a,b]=batch[i];
                if(tech=="illumina"){auto r=map_pair(a,b,idx,lib);lines[i]=sam_line(a,r.a,r.mapped1,r.mq1,ref,1,&r.b,r.mapped2,r.proper)+sam_line(b,r.b,r.mapped2,r.mq2,ref,2,&r.a,r.mapped1,r.proper);
                    if(r.proper&&r.mq1>=30&&r.mq2>=30)sizes[i]=r.frag;
                }else{auto[c,mq]=map_long(a,idx,tech);lines[i]=sam_line(a,c,c.cid>=0,mq,ref);}}
            for(auto&s:lines)out<<s;
            if(tech=="illumina"&&!lib.learned){vector<int> x;for(int n:sizes)if(n>0)x.push_back(n);if(x.size()>100){sort(x.begin(),x.end());lib.mean=x[x.size()/2];vector<int>dev;for(int n:x)dev.push_back(abs(n-int(lib.mean)));sort(dev.begin(),dev.end());lib.sd=max(20.0,1.4826*dev[dev.size()/2]);lib.learned=true;cerr<<"library: mean "<<lib.mean<<", sd "<<lib.sd<<'\n';}}
            count+=batch.size();if(count%65536==0)cerr<<"mapped "<<count<<(tech=="illumina"?" pairs":" reads")<<", "<<seconds()-t<<" s\n";
        }
        cerr<<"done: "<<count<<", mapping "<<seconds()-t<<" s\n";
        if(!out)throw runtime_error("Error writing SAM");
    }catch(const exception&e){cerr<<"Seedweave: "<<e.what()<<'\n';return 1;}
    return 0;
}

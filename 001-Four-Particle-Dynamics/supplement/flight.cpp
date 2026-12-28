// Exact event-to-event dynamics on the infinite plane. Points are cells in
// a width-w square at phase zero. All future events are timed by ray intersections.
// The code detects a repeated state, never infers recurrence from a large count.
#ifdef NDEBUG
#error Assertions are required
#endif
#include <array>
#include <algorithm>
#include <cassert>
#include <climits>
#include <iostream>
#include <map>
#include <vector>
#include <cstdlib>
using namespace std;
using Ray=array<int,4>;   // current (u,v) and incoming (du,dv)
using State=array<Ray,4>;
using Event=array<int,4>; // time, u, v, number present
static Ray from_cell(int x,int y){
    int a=x-x%2,b=y-y%2,i=1-2*(x%2),j=1-2*(y%2);
    return {(a+b)/2,(a-b)/2,(i+j)/2,(i-j)/2};
}
// Constant directions between meetings. Negative or non-integer roots do not count.
int next_time(Ray a,Ray b){
    int h=INT_MAX;
    for(int k=0;k<2;k++){
        int x=b[k]-a[k],v=a[k+2]-b[k+2];
        if(!v){if(x)return INT_MAX;continue;}
        if(x%v || x/v<0 || (h!=INT_MAX && h!=x/v))return INT_MAX;
        h=x/v;
    }
    assert(h!=INT_MAX);
    return h;
}
int evolve(State x,int n,vector<Event>& events){
    events.clear();
    array<State,16> saved;
    array<int,16> time;
    int t=0,k=0;
    for(;;){
        int dt=INT_MAX;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)dt=min(dt,next_time(x[i],x[j]));
        if(dt==INT_MAX)return 0;
        // Guard only against runaway tests. Hitting it aborts, with no classification.
        assert(dt<1000000 && k<16);
        t+=dt;
        for(int i=0;i<n;i++){
            Ray& r=x[i]; r[0]+=dt*r[2];r[1]+=dt*r[3];
            assert(((r[0]+r[1]-t)%2)==0);
        }
        sort(x.begin(),x.begin()+n);
        for(int j=0;j<k;j++)if(saved[j]==x && !((t-time[j])%2)){
            assert(j==0); // reversible
            return t-time[j];
        }
        saved[k]=x;time[k]=t;k++;
        for(int i=0,j;i<n;i=j){
            for(j=i+1;j<n && x[j][0]==x[i][0] && x[j][1]==x[i][1];j++);
            if(j-i==1)continue;
            events.push_back({t,x[i][0],x[i][1],j-i});
            bool opposite=(j-i==2 && x[i][2]+x[i+1][2]==0 && x[i][3]+x[i+1][3]==0);
            for(int a=i;a<j;a++){
                if(opposite)swap(x[a][2],x[a][3]);
                else {x[a][2]*=-1;x[a][3]*=-1;}
            }
        }
        for(int i=0;i<n;i++){x[i][0]+=x[i][2];x[i][1]+=x[i][3];}
        ++t;
    }
}
// Separate prediction from the four original occupied cells. The result
// is zero for eventual free flight and the least full period otherwise.
int predict(const array<int,4>& v,int n,int w){
    if(n!=4)return 0;
    int x=v[0]%w,y=v[0]/w,z=v[3]%w,t=v[3]/w;
    if(z<=x || t<=y || !((z-x)%2) || !((t-y)%2) || (x+y)%2==0)return 0;
    if(v[1]!=w*y+z || v[2]!=w*t+x)return 0;
    return (z-x)+(t-y);
}
int main(int argc,char** argv){
    assert(argc==2||argc==3);
    int w=atoi(argv[1]);assert(w>=2 && w<=12);
    const int m=w*w;
    array<Ray,144> a;
    for(int i=0;i<m;i++)a[i]=from_cell(i%w,i/w);
    for(int n=1;n<=4;n++){
        array<int,4> index{0,1,2,3};
        array<long long,5> cnt{};map<int,long long> periods;
        vector<Event> events;events.reserve(16);
        long long total=0,periodic=0;
        for(;;){
            total++;State st{};
            for(int i=0;i<n;i++)st[i]=a[index[i]];
            int period=evolve(st,n,events);
            assert(period==predict(index,n,w));
            if(argc==3){
                for(int i=0;i<n;i++)cout<<index[i]<<' ';
                cout<<period;
                for(auto v:events)for(auto z:v)cout<<' '<<z;
                cout<<'\n';
            }
            if(period){periodic++;periods[period]++;}
            else {
                if(events.size()>4){cerr<<"counterexample";for(int i=0;i<n;i++)cerr<<' '<<index[i];cerr<<'\n';return 2;}
                cnt[events.size()]++;
            }
            int i=n-1;
            while(i>=0 && index[i]==m-n+i)i--;
            if(i<0)break;
            index[i]++;
            for(int j=i+1;j<n;j++)index[j]=index[j-1]+1;
        }
        if(argc==2){
            cout<<w<<','<<n<<','<<total;
            for(auto x:cnt)cout<<','<<x;
            cout<<','<<periodic<<',';
            bool sep=false;
            for(auto kv:periods){if(sep)cout<<' ';cout<<kv.first<<'/'<<kv.second;sep=true;}
            cout<<'\n';
        }
    }
}

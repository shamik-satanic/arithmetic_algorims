#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>

using namespace std;

// ================= ORDER =================

enum class MO { LEX, GRLEX };

string oname(MO o){
    return (o==MO::LEX ? "lex" : "grlex");
}

bool monomGt(const vector<int>& a, const vector<int>& b, MO ord){
    auto deg=[](const vector<int>& v){
        int s=0; for(int x:v)s+=x; return s;
    };

    if(ord==MO::LEX){
        for(int i=0;i<(int)a.size();i++)
            if(a[i]!=b[i]) return a[i]>b[i];
        return false;
    }else{
        int da=deg(a), db=deg(b);
        if(da!=db) return da>db;
        for(int i=0;i<(int)a.size();i++)
            if(a[i]!=b[i]) return a[i]>b[i];
        return false;
    }
}

// ================= MONOM =================

struct Mon{
    vector<int> e;
    Mon(int n=0):e(n,0){}
    Mon(vector<int> v):e(v){}

    bool operator==(const Mon& o) const { return e==o.e; }
};

// ================= POLY =================

struct Poly{
    int n;
    MO ord;
    vector<pair<double,Mon>> t;

    Poly(int n_, MO o):n(n_),ord(o){}

    void add(double c, vector<int> e){
        if(fabs(c)<1e-9) return;
        Mon m(e);

        for(auto& [cf,mo]:t){
            if(mo==m){
                cf+=c;
                normalize();
                return;
            }
        }
        t.push_back({c,m});
        sortTerms();
    }

    void normalize(){
        t.erase(remove_if(t.begin(),t.end(),
            [](auto& x){return fabs(x.first)<1e-9;}),t.end());
    }

    void sortTerms(){
        sort(t.begin(),t.end(),[&](auto& a,auto& b){
            return monomGt(a.second.e,b.second.e,ord);
        });
        normalize();
    }

    bool zero() const { return t.empty(); }

    Mon lm() const { return t.front().second; }
    double lc() const { return t.front().first; }

    string str() const{
        if(zero()) return "0";
        string s;
        for(int i=0;i<(int)t.size();i++){
            auto [c,m]=t[i];
            if(i>0) s+=(c>=0?" + ":" - ");
            else if(c<0) s+="-";

            double ac=fabs(c);
            if(!(fabs(ac-1)<1e-9 && m.e!=vector<int>(n,0)))
                s+=to_string(ac);

            for(int j=0;j<n;j++){
                if(m.e[j]){
                    s+=string(1,"xyz"[j]);
                    if(m.e[j]>1) s+="^"+to_string(m.e[j]);
                }
            }
        }
        return s;
    }
};

// ================= OPERATIONS =================

bool monomialDivides(const Mon& a,const Mon& b){
    for(int i=0;i<(int)a.e.size();i++)
        if(a.e[i]>b.e[i]) return false;
    return true;
}

Mon subMon(const Mon& a,const Mon& b){
    vector<int> r(a.e.size());
    for(int i=0;i<(int)r.size();i++) r[i]=a.e[i]-b.e[i];
    return Mon(r);
}

Mon addMon(const Mon& a,const Mon& b){
    vector<int> r(a.e.size());
    for(int i=0;i<(int)r.size();i++) r[i]=a.e[i]+b.e[i];
    return Mon(r);
}

Poly mulMon(const Poly& f,const Mon& m,double c){
    Poly r(f.n,f.ord);
    for(auto& [cf,mo]:f.t){
        Mon nm=addMon(mo,m);
        r.add(cf*c,nm.e);
    }
    return r;
}

Poly subPoly(const Poly& a,const Poly& b){
    Poly r=a;
    for(auto& [c,m]:b.t)
        r.add(-c,m.e);
    return r;
}



void divide(const Poly& f,const vector<Poly>& F,
            vector<Poly>& Q,Poly& R)
{
    int s=F.size();
    Q.clear();
    for(int i=0;i<s;i++)
        Q.emplace_back(f.n,f.ord);

    R=Poly(f.n,f.ord);
    Poly p=f;

    while(!p.zero()){
        bool divided=false;

        Mon LTp=p.lm();
        double cp=p.lc();

        for(int i=0;i<s;i++){
            if(F[i].zero()) continue;

            Mon LTfi=F[i].lm();
            double cfi=F[i].lc();

            if(monomialDivides(LTfi,LTp)){
                Mon m=subMon(LTp,LTfi);
                double coef=cp/cfi;

                Q[i].add(coef,m.e);
                Poly tmp=mulMon(F[i],m,coef);
                p=subPoly(p,tmp);
                p.sortTerms();

                divided=true;
                break;
            }
        }

        if(!divided){
            R.add(cp,LTp.e);
            p.add(-cp,LTp.e);
            p.sortTerms();
        }
    }
}

// ================= PRINT =================

void runDivision(string title, Poly f, vector<Poly> F){
    vector<Poly> Q;
    Poly R(f.n,f.ord);

    divide(f,F,Q,R);

    cout<<"\n"<<title<<"\n";
    cout<<"  f = "<<f.str()<<"\n";
    for(int i=0;i<(int)F.size();i++)
        cout<<"  f"<<i+1<<" = "<<F[i].str()<<"\n";

    for(int i=0;i<(int)Q.size();i++)
        cout<<"  a"<<i+1<<" = "<<Q[i].str()<<"\n";

    cout<<"  r = "<<R.str()<<"\n";
}

// ================= EXERCISES =================

void ex4(){
    cout<<"\n===== УПРАЖНЕНИЯ §3 =====\n";

    // -------- 1(a) --------
    for(auto ord:{MO::LEX,MO::GRLEX}){
        Poly f(3,ord);
        f.add(1,{1,2,0});
        f.add(1,{3,2,0});
        f.add(-1,{0,1,0});
        f.add(1,{0,0,0});

        Poly f1(3,ord);
        f1.add(1,{1,2,0});
        f1.add(-1,{1,0,0});

        Poly f2(3,ord);
        f2.add(1,{1,0,0});
        f2.add(-3,{0,0,0});

        runDivision("\n[1a "+oname(ord)+"]",f,{f1,f2});
    }

    // -------- 1(b) --------
    {
        Poly f(3,MO::LEX);
        f.add(1,{1,2,0});
        f.add(1,{3,2,0});
        f.add(-1,{0,1,0});
        f.add(1,{0,0,0});

        Poly f1(3,MO::LEX);
        f1.add(1,{1,0,0});
        f1.add(-3,{0,0,0});

        Poly f2(3,MO::LEX);
        f2.add(1,{1,2,0});
        f2.add(-1,{1,0,0});

        runDivision("\n[1b смена порядка]",f,{f1,f2});
    }

    // -------- 2(a) --------
    {
        Poly f(3,MO::LEX);
        f.add(1,{1,2,2});
        f.add(1,{1,1,0});
        f.add(-1,{0,1,1});

        Poly g1(3,MO::LEX);
        g1.add(1,{1,0,0});
        g1.add(-1,{0,2,0});

        Poly g2(3,MO::LEX);
        g2.add(1,{0,1,0});
        g2.add(-1,{0,0,3});

        Poly g3(3,MO::LEX);
        g3.add(1,{0,0,2});
        g3.add(-1,{0,0,0});

        runDivision("\n[2a]",f,{g1,g2,g3});
    }

    // -------- 2(b) --------
    {
        Poly f(3,MO::LEX);
        f.add(1,{1,2,2});
        f.add(1,{1,1,0});
        f.add(-1,{0,1,1});

        Poly g1(3,MO::LEX);
        g1.add(1,{0,1,0});
        g1.add(-1,{0,0,3});

        Poly g2(3,MO::LEX);
        g2.add(1,{0,0,2});
        g2.add(-1,{0,0,0});

        Poly g3(3,MO::LEX);
        g3.add(1,{1,0,0});
        g3.add(-1,{0,2,0});

        runDivision("\n[2b циклический порядок]",f,{g1,g2,g3});
    }
}


int main(){
    cout<<"====================================\n";
    cout<<" Polynomial Division (Cox §3)\n";
    cout<<"====================================\n";

    ex4();

    cout<<"\n====================================\n";
    return 0;
}
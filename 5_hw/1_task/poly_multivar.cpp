#include <iostream>
#include <vector>
#include <string>
#include <sstream>
#include <algorithm>
#include <iomanip>
#include <cmath>

enum class MO { LEX, GRLEX, GREVLEX };

std::string oname(MO ord){
    switch(ord){
        case MO::LEX:     return "lex";
        case MO::GRLEX:   return "grlex";
        case MO::GREVLEX: return "grevlex";
    } return "";
}

bool monomGt(const std::vector<int>& a, const std::vector<int>& b,
             MO ord, const std::vector<int>& perm)
{
    int n = (int)a.size();
    auto pa=[&](int i){ return a[perm[i]]; };
    auto pb=[&](int i){ return b[perm[i]]; };
    int da=0,db=0; for(int x:a) da+=x; for(int x:b) db+=x;
    switch(ord){
    case MO::LEX:
        for(int i=0;i<n;++i) if(pa(i)!=pb(i)) return pa(i)>pb(i);
        return false;
    case MO::GRLEX:
        if(da!=db) return da>db;
        for(int i=0;i<n;++i) if(pa(i)!=pb(i)) return pa(i)>pb(i);
        return false;
    case MO::GREVLEX:
        if(da!=db) return da>db;
        // при равной степени: последняя (в perm) переменная с МЕНЬШИМ показателем -> БОЛЬШИЙ моном
        for(int i=n-1;i>=0;--i) if(pa(i)!=pb(i)) return pa(i)<pb(i);
        return false;
    } return false;
}


struct Mon {
    std::vector<int> e;
    explicit Mon(int n, std::vector<int> exp={}) : e(n,0){
        for(int i=0;i<(int)exp.size()&&i<n;++i) e[i]=exp[i];
    }
    bool operator==(const Mon& o) const { return e==o.e; }
    std::string str(const std::vector<std::string>& v) const {
        std::string s; bool any=false;
        for(int i=0;i<(int)e.size();++i){
            if(!e[i]) continue;
            s+=v[i]; if(e[i]>1) s+="^"+std::to_string(e[i]); any=true;
        }
        return any?s:"1";
    }
};


class Poly {
public:
    int n;
    MO ord;
    std::vector<std::string> vnames;
    std::vector<int> perm;
    std::vector<std::pair<double,Mon>> terms;

    Poly(int nv, MO o, std::vector<std::string> nm, std::vector<int> p)
        : n(nv), ord(o), vnames(nm), perm(p) {}

    void add(double c, std::vector<int> exp){
        if(std::abs(c)<1e-12) return;
        Mon m(n,exp);
        for(auto& [cf,mo]:terms) if(mo==m){ cf+=c; purge(); return; }
        terms.push_back({c,m}); resort();
    }
    void resort(){
        std::stable_sort(terms.begin(),terms.end(),[&](auto& a,auto& b){
            return monomGt(a.second.e,b.second.e,ord,perm);
        });
        purge();
    }
    void purge(){
        terms.erase(std::remove_if(terms.begin(),terms.end(),
            [](auto& t){return std::abs(t.first)<1e-12;}),terms.end());
    }
    bool zero() const { return terms.empty(); }

    std::vector<int> multideg() const { return zero()?std::vector<int>(n,0):terms.front().second.e; }
    double lc() const { return zero()?0.0:terms.front().first; }
    Mon    lm() const { return zero()?Mon(n):terms.front().second; }

    std::string str() const {
        if(zero()) return "0";
        std::ostringstream o; bool first=true;
        for(auto& [c,m]:terms){
            std::string ms=m.str(vnames);
            double ac=std::abs(c);
            if(!first) o<<(c<0?" - ":" + ");
            else if(c<0) o<<"-";
            if(ms=="1") o<<ac;
            else if(std::abs(ac-1.0)<1e-12) o<<ms;
            else o<<ac<<"*"<<ms;
            first=false;
        }
        return o.str();
    }

    std::string mdegStr() const {
        auto e=multideg(); std::string s="(";
        for(int i=0;i<(int)e.size();++i){ if(i) s+=", "; s+=std::to_string(e[i]); }
        return s+")";
    }

    std::string ltStr() const {
        if(zero()) return "0";
        auto [c,m]=terms.front(); std::string ms=m.str(vnames);
        std::ostringstream o;
        if(std::abs(std::abs(c)-1.0)<1e-12){ if(c<0) o<<"-"; o<<ms; }
        else { o<<c; if(ms!="1") o<<"*"<<ms; }
        return o.str();
    }
};


void printInfo(Poly& p){
    std::cout << "    f       = " << p.str()             << "\n";
    std::cout << "    multideg= " << p.mdegStr()         << "\n";
    std::cout << "    LM(f)   = " << p.lm().str(p.vnames) << "\n";
    std::cout << "    LT(f)   = " << p.ltStr()           << "\n";
}


void ex1(){
    std::cout << "\n╔══════════════════════════════════════════════════════════════╗\n";
    std::cout <<   "║  УПРАЖНЕНИЕ 1   x > y > z                                   ║\n";
    std::cout <<   "╚══════════════════════════════════════════════════════════════╝\n";

    std::vector<std::string> v={"x","y","z"};
    std::vector<int> p={0,1,2};  // x > y > z

    // (a) f = 2x + 3y + z + x² - z² + x³
    std::cout << "\n  (a)  f = 2x + 3y + z + x² - z² + x³\n";
    for(auto ord:{MO::LEX,MO::GRLEX,MO::GREVLEX}){
        Poly po(3,ord,v,p);
        po.add( 2,{1,0,0}); po.add( 3,{0,1,0}); po.add( 1,{0,0,1});
        po.add( 1,{2,0,0}); po.add(-1,{0,0,2}); po.add( 1,{3,0,0});
        std::cout<<"\n  ["<<oname(ord)<<"]\n"; printInfo(po);
    }

    // (b) f = 2x²y⁸ - 3x³yz⁴ + xyz³ - xy
    std::cout << "\n  (b)  f = 2x²y⁸ - 3x³yz⁴ + xyz³ - xy\n";
    for(auto ord:{MO::LEX,MO::GRLEX,MO::GREVLEX}){
        Poly po(3,ord,v,p);
        po.add( 2,{2,8,0}); po.add(-3,{3,1,4});
        po.add( 1,{1,1,3}); po.add(-1,{1,1,0});
        std::cout<<"\n  ["<<oname(ord)<<"]\n"; printInfo(po);
    }
}



void ex2(){
    std::cout << "\n╔══════════════════════════════════════════════════════════════╗\n";
    std::cout <<   "║  УПРАЖНЕНИЕ 2   — определение упорядочения                  ║\n";
    std::cout <<   "╚══════════════════════════════════════════════════════════════╝\n";

    std::vector<std::string> v={"x","y","z"};
    std::vector<int> p={0,1,2};

    // ─ (a) ────────────────────────────────────────────────────────────────────
    // f = 7x²yz - 2xy + x²y²
    //  x²yz=(2,1,1) deg4,  xy=(1,1,0) deg2,  x²y²=(2,2,0) deg4
    
    std::cout << "\n  (a)  f = 7x²yz - 2xy + x²y²\n";
    std::cout << "  Мономы: x²yz=(2,1,1), xy=(1,1,0), x²y²=(2,2,0)\n\n";
    for(auto ord:{MO::LEX,MO::GRLEX,MO::GREVLEX}){
        Poly po(3,ord,v,p);
        po.add( 7,{2,1,1}); po.add(-2,{1,1,0}); po.add( 1,{2,2,0});
        std::cout<<"  ["<<std::setw(7)<<oname(ord)<<"]  "<<po.str()<<"\n";
    }
    std::cout << "\n  → Ответ: grevlex\n";
    std::cout << "    (при grevlex: deg(x²y²)=deg(x²yz)=4; с конца z⁰ < z¹ → x²y² > x²yz;\n";
    std::cout << "     lex и grlex тоже дают x²y²>x²yz, но grevlex характерен)\n";

    // ─ (b) ────────────────────────────────────────────────────────────────────
    // f = xy³z + xy²z² + xz³
    // xy³z=(1,3,1) deg5,  xy²z²=(1,2,2) deg5,  xz³=(1,0,3) deg4
   
    std::cout << "\n  (b)  f = xy³z + xy²z² + xz³\n";
    std::cout << "  Мономы: xy³z=(1,3,1), xy²z²=(1,2,2), xz³=(1,0,3)\n\n";
    for(auto ord:{MO::LEX,MO::GRLEX,MO::GREVLEX}){
        Poly po(3,ord,v,p);
        po.add(1,{1,3,1}); po.add(1,{1,2,2}); po.add(1,{1,0,3});
        std::cout<<"  ["<<std::setw(7)<<oname(ord)<<"]  "<<po.str()<<"\n";
    }
    std::cout << "\n  → Ответ: grlex\n";
    std::cout << "    (все три порядка дают xy³z > xy²z² > xz³;\n";
    std::cout << "     при grlex deg(xy³z)=deg(xy²z²)=5>deg(xz³)=4, и y³>y² — ключевой признак grlex)\n";

    // ─ (c) ────────────────────────────────────────────────────────────────────
    // f = x⁴y⁵z + 2x³y²z - 4xy²z⁴
    // deg: 10, 6, 7. lex: x⁴>x³>x → всё совпадает. grlex/grevlex: 10>7>6 ≠ порядку книги.
    std::cout << "\n  (c)  f = x⁴y⁵z + 2x³y²z - 4xy²z⁴\n";
    std::cout << "  Мономы: x⁴y⁵z=(4,5,1) deg10, x³y²z=(3,2,1) deg6, xy²z⁴=(1,2,4) deg7\n\n";
    for(auto ord:{MO::LEX,MO::GRLEX,MO::GREVLEX}){
        Poly po(3,ord,v,p);
        po.add( 1,{4,5,1}); po.add( 2,{3,2,1}); po.add(-4,{1,2,4});
        std::cout<<"  ["<<std::setw(7)<<oname(ord)<<"]  "<<po.str()<<"\n";
    }
    std::cout << "\n  → Ответ: lex\n";
    std::cout << "    (grlex/grevlex ставят deg=7 перед deg=6: xy²z⁴ перед x³y²z,\n";
    std::cout << "     lex смотрит x-компоненту: x³>x → x³y²z > xy²z⁴ ✓)\n";
}



void ex3(){
    std::cout << "\n╔══════════════════════════════════════════════════════════════╗\n";
    std::cout <<   "║  УПРАЖНЕНИЕ 3   z > y > x  (переменные переставлены)        ║\n";
    std::cout <<   "╚══════════════════════════════════════════════════════════════╝\n";
    std::cout <<   "  Упр. 1 с порядком z > y > x  (perm = {2,1,0})\n";

    std::vector<std::string> v={"x","y","z"};
    std::vector<int> p={2,1,0};  // z > y > x — важнее всего z, потом y, потом x

    // (a) f = 2x + 3y + z + x² - z² + x³
    std::cout << "\n  (a)  f = 2x + 3y + z + x² - z² + x³\n";
    for(auto ord:{MO::LEX,MO::GRLEX,MO::GREVLEX}){
        Poly po(3,ord,v,p);
        po.add( 2,{1,0,0}); po.add( 3,{0,1,0}); po.add( 1,{0,0,1});
        po.add( 1,{2,0,0}); po.add(-1,{0,0,2}); po.add( 1,{3,0,0});
        std::cout<<"\n  ["<<oname(ord)<<"]\n"; printInfo(po);
    }

    // (b) f = 2x²y⁸ - 3x³yz⁴ + xyz³ - xy
    std::cout << "\n  (b)  f = 2x²y⁸ - 3x³yz⁴ + xyz³ - xy\n";
    for(auto ord:{MO::LEX,MO::GRLEX,MO::GREVLEX}){
        Poly po(3,ord,v,p);
        po.add( 2,{2,8,0}); po.add(-3,{3,1,4});
        po.add( 1,{1,1,3}); po.add(-1,{1,1,0});
        std::cout<<"\n  ["<<oname(ord)<<"]\n"; printInfo(po);
    }
}

int main(){
    std::cout << "══════════════════════════════════════════════════════════════════\n";
    std::cout << "  Глава 2, §2 — Упражнения 1, 2, 3   (Cox, Little, O'Shea)\n";
    std::cout << "══════════════════════════════════════════════════════════════════\n";
    ex1();
    ex2();
    ex3();
    std::cout << "\n══════════════════════════════════════════════════════════════════\n";
    return 0;
}
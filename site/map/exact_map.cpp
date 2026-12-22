// cfREISD theoretical fragment remapping 1.0.0. C++17 + zlib.
#include <algorithm>
#include <array>
#include <climits>
#include <cstring>
#include <cctype>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <zlib.h>

namespace fs=std::filesystem;
using std::string;
void require(bool value,const string& message){if(!value) throw std::runtime_error(message);}
struct Contig {string name; uint64_t offset, length;};
std::vector<Contig> contigs(const fs::path& dir){
    std::ifstream in(dir/"contigs.tsv");
    std::vector<Contig> c; Contig t;
    while(in >> t.name >> t.offset >> t.length) c.push_back(t);
    require(in.eof() && !c.empty(),"Reference contig metadata unavailable");return c;
}
void build(const char* input,const fs::path& dir){
    gzFile fasta=gzopen(input,"rb");require(fasta!=nullptr,"Cannot open reference");
    gzbuffer(fasta,1<<20);std::ofstream seq(dir/"genome.bin",std::ios::binary),tab(dir/"contigs.tsv");
    string chrom;uint64_t offset=0,length=0;std::set<string> used;char line[65536];
    auto finish=[&](){if(!chrom.empty()){require(length>0,"Empty contig");tab<<chrom<<'\t'<<offset<<'\t'<<length<<'\n';offset+=length;length=0;}};
    while(gzgets(fasta,line,sizeof(line))){
        if(line[0]=='>'){finish();string h(line+1);chrom=h.substr(0,h.find_first_of(" \t\r\n"));
            require(!chrom.empty() && used.insert(chrom).second,"Empty or duplicate FASTA record");continue;}
        size_t n=0;for (char* p=line;*p;++p){
            if(*p==' '||*p=='\r'||*p=='\n'||*p=='\t')continue;
            char b=std::toupper(static_cast<unsigned char>(*p));
            require(std::strchr("ACGTRYSWKMBDHVN",b)!=nullptr,"Invalid IUPAC DNA in FASTA");line[n++]=b;
        }
        require(!n||!chrom.empty(),"Missing FASTA header");seq.write(line,n);length+=n;
    }
    finish();require(gzeof(fasta)&&gzclose(fasta)==Z_OK,"Truncated or corrupt FASTA");
    seq.close();tab.close();require(seq.good()&&tab.good()&&!used.empty(),"Reference cache write failed");
}
int code(char c){switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}}
unsigned iupac(char c){
    const string codes="ACGTRYSWKMBDHVN";
    const unsigned mask[]={1,2,4,8,5,10,6,9,12,3,14,13,11,7,15};
    auto pos=codes.find(c);require(pos!=string::npos,"Unsupported motif base");return mask[pos];
}
string revcomp(string query){
    const string from="ACGTRYSWKMBDHVN",to="TGCAYRSWMKVHDBN";
    std::reverse(query.begin(),query.end());
    for(auto& b:query){auto p=from.find(b);require(p!=string::npos,"Unsupported DNA");b=to[p];}return query;
}
struct Pattern {
    uint64_t mask[4]{}, last_bit; size_t length,offset;
    Pattern(const string& motif,size_t off):length(motif.size()),offset(off){
        require(length>=1 && length<=63 && offset<=length,"Invalid motif or cut offset");last_bit=uint64_t(1)<<(length-1);
        for(size_t i=0;i<length;++i)for(int b=0;b<4;++b)if(iupac(motif[i])&(1u<<b))mask[b]|=uint64_t(1)<<i;
    }
};
struct Fragment {uint32_t chr,start,end;bool left,right;};
void digest(const fs::path& dir,const char* motifs,const char* canonical,int low,int high,const string& ends,
            uint64_t limit,uint32_t seed,const char* sample,const char* count_path){
    std::vector<Pattern> patterns;string motif,chr;
    std::ifstream m(motifs),c(canonical);
    while(m>>motif){
        auto cut=motif.find('^');require(cut!=string::npos && cut==motif.rfind('^'),"Missing or multiple cut marks");
        motif.erase(cut,1);patterns.emplace_back(motif,cut);
        string rc=revcomp(motif);if(rc!=motif)patterns.emplace_back(rc,motif.size()-cut);
    }
    require(!patterns.empty()&&patterns.size()<=4,"Expected one enzyme or one pair");
    std::set<string> allowed;while(c>>chr)allowed.insert(chr);
    auto chromosomes=contigs(dir);uint64_t eligible=0;std::vector<Fragment> chosen;
    std::ifstream genome(dir/"genome.bin",std::ios::binary);std::ofstream out(sample);
    require(genome.good()&&out.good(),"Cannot read reference or write queries");
    auto write=[&](const Fragment& f,const string& bases){
        out<<chromosomes[f.chr].name<<'\t'<<f.start<<'\t'<<f.end<<'\t'<<f.left<<'\t'<<f.right<<'\t'<<bases<<'\n';
    };
    for(uint32_t ci=0;ci<chromosomes.size();++ci){
        const auto& ch=chromosomes[ci];if(!allowed.count(ch.name))continue;
        require(ch.length<UINT32_MAX,"Chromosome too long for this build");string seq(ch.length,'\0');
        genome.seekg(ch.offset);require(bool(genome.read(seq.data(),seq.size())),"Incomplete chromosome");
        std::vector<unsigned char> cuts(seq.size()+1,0);
        for(const Pattern& p:patterns){
            uint64_t state=0;
            for(size_t i=0;i<seq.size();++i){
                int b=code(seq[i]);state=b<0?0:((state<<1)|1)&p.mask[b];
                if(state&p.last_bit)cuts[i+1-p.length+p.offset]=1;
            }
        }
        uint32_t start=0;
        for(uint32_t end=1;end<=ch.length;++end){
            if(end!=ch.length&&!cuts[end])continue;
            const bool left=cuts[start],right=cuts[end];
            uint32_t length=end-start;
            if(length>=uint32_t(low)&&length<=uint32_t(high)&&(ends=="both_end"?(left&&right):(left||right))){
                ++eligible; Fragment f{ci,start,end,left,right};
                if(!limit)write(f,seq.substr(start,length));
                else if(chosen.size()<limit)chosen.push_back(f);
                else{
                    seed=1664525u*seed+1013904223u;
                    uint64_t pos=uint64_t((static_cast<unsigned __int128>(seed)*eligible)>>32);
                    if(pos<limit)chosen[pos]=f;
                }
            }
            start=end;
        }
    }
    // Retain the deterministic reservoir's membership, then use stable source order in output.
    std::sort(chosen.begin(),chosen.end(),[](const auto& a,const auto& b){return std::tie(a.chr,a.start)<std::tie(b.chr,b.start);});
    for(const auto& f:chosen){
        string seq(f.end-f.start,'\0');genome.seekg(chromosomes[f.chr].offset+f.start);
        require(bool(genome.read(seq.data(),seq.size())),"Incomplete sampled fragment");write(f,seq);
    }
    out.close();std::ofstream stats(count_path);stats<<eligible<<'\n';stats.close();require(out.good()&&stats.good(),"Digest output write failed");
}

struct Loc {uint32_t contig;uint64_t pos;char strand;};
bool earlier(const Loc& a,const Loc& b){return std::tie(a.contig,a.pos)<std::tie(b.contig,b.pos);}
struct Hit {uint64_t count=0; unsigned length=0;std::array<Loc,2> first{};};
struct Node {int next[4]{-1,-1,-1,-1};int fail=0,link=-1,hit=-1;};
struct Query {int forward=-1,reverse=-1;};
class Automaton {
public:
    std::vector<Node> nodes{1};std::vector<Hit> hits;
    int add(const string& query){
        int id=0;
        for(char ch:query){
            int b=code(ch);int to=nodes[id].next[b];
            if(to<0){to=nodes.size();nodes[id].next[b]=to;nodes.emplace_back();}
            id=to;
        }
        if(nodes[id].hit<0){nodes[id].hit=hits.size();hits.emplace_back();hits.back().length=query.size();}
        return nodes[id].hit;
    }
    void complete(){
        std::queue<int> q;
        for(int b=0;b<4;++b){int child=nodes[0].next[b];if(child<0)nodes[0].next[b]=0;else q.push(child);}
        while(!q.empty()){
            int v=q.front();q.pop();const int fail=nodes[v].fail;
            nodes[v].link=nodes[fail].hit>=0?fail:nodes[fail].link;
            for(int b=0;b<4;++b){int child=nodes[v].next[b];
                if(child<0)nodes[v].next[b]=nodes[fail].next[b];
                else{nodes[child].fail=nodes[fail].next[b];q.push(child);}
            }
        }
    }
    void record(int id,uint32_t ci,uint64_t end){
        auto& h=hits[id];if(h.count<2)h.first[h.count]={ci,end-h.length,'+'};++h.count;
    }
};
void match(const fs::path& dir,const char* input,const char* output){
    auto cs=contigs(dir);std::ifstream in(input);string seq;std::vector<Query> queries;Automaton ac;
    while(std::getline(in,seq)){
        require(!seq.empty(),"Empty fragment");
        if(seq.find_first_not_of("ACGT")!=string::npos){queries.emplace_back();continue;}
        string rc=revcomp(seq);int f=ac.add(seq),r=rc==seq?f:ac.add(rc);queries.push_back({f,r});
    }
    require(in.eof(),"Query read failure");
    ac.complete();std::ifstream genome(dir/"genome.bin",std::ios::binary);require(genome.good(),"Missing reference cache");
    std::vector<char> block(1<<20);
    for(uint32_t ci=0;ci<cs.size()&&!ac.hits.empty();++ci){
        uint64_t read=0;int v=0;genome.seekg(cs[ci].offset);
        while(read<cs[ci].length){
            size_t n=std::min<uint64_t>(block.size(),cs[ci].length-read);
            require(bool(genome.read(block.data(),n)),"Reference truncated");
            for(size_t j=0;j<n;++j){int b=code(block[j]);if(b<0){v=0;continue;}
                v=ac.nodes[v].next[b];if(ac.nodes[v].hit>=0)ac.record(ac.nodes[v].hit,ci,read+j+1);
                for(int t=ac.nodes[v].link;t>=0;t=ac.nodes[t].link)ac.record(ac.nodes[t].hit,ci,read+j+1);
            }
            read+=n;
        }
    }
    std::ofstream out(output);
    for(const auto& q:queries){
        if(q.forward<0){out<<"ambiguous\t0\t.\t.\n";continue;}
        std::vector<Loc> first;auto& f=ac.hits[q.forward];uint64_t total=f.count;
        auto collect=[&](const Hit& hit,char strand){
            for(unsigned i=0;i<std::min<uint64_t>(2,hit.count);++i){auto loc=hit.first[i];loc.strand=strand;first.push_back(loc);}
        };
        if(q.forward==q.reverse)collect(f,'=');
        else{auto& r=ac.hits[q.reverse];total+=r.count;collect(f,'+');collect(r,'-');}
        std::sort(first.begin(),first.end(),earlier);
        out<<(total>1?"multiple":total?"unique":"unmapped")<<'\t'<<total;
        for(size_t i=0;i<2;++i){
            if(i>=first.size())out<<"\t.";
            else{const auto& l=first[i];out<<'\t'<<cs[l.contig].name<<':'<<l.pos<<'-'<<(l.pos+f.length)<<':'<<l.strand;}
        }out<<'\n';
    }
    out.close();require(out.good(),"Failed writing alignments");
}
int main(int argc,char** argv){
    try{
        string cmd=argc>1?argv[1]:"";
        if(cmd=="index"&&argc==4)build(argv[2],argv[3]);
        else if(cmd=="digest"&&argc==12)digest(argv[2],argv[3],argv[4],std::stoi(argv[5]),std::stoi(argv[6]),argv[7],std::stoull(argv[8]),std::stoul(argv[9]),argv[10],argv[11]);
        else if(cmd=="map"&&argc==5)match(argv[2],argv[3],argv[4]);
        else throw std::runtime_error("Unsupported native command line");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}return 0;
}

// Count cliques by size in a headerless graph6 file on 640 vertices.
// The candidate set always contains only vertices larger than the current prefix.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

constexpr int n=640;
using Mask = std::array<std::uint64_t,n/64>;
Mask neighbors[n];
std::uint64_t counts[n+1];
int largest, stack_vertices[n], sample[n];

void extend(Mask candidates, int depth, int first) {
    for (int b=first;b<n/64;++b) {
        while (candidates[b]) {
            const int x=64*b+__builtin_ctzll(candidates[b]);
            candidates[b]&=candidates[b]-1;
            stack_vertices[depth]=x;
            ++counts[depth+1];
            if (depth>=largest) {
                largest=depth+1;
                for (int j=0;j<largest;++j) sample[j]=stack_vertices[j];
            }
            Mask next{};
            std::uint64_t nonempty=0;
            for (int j=b;j<n/64;++j) {
                next[j]=candidates[j]&neighbors[x][j];
                nonempty|=next[j];
            }
            if (nonempty) extend(next,depth+1,b);
        }
    }
}

int main(int argc,char** argv) {
    if (argc!=2) throw std::runtime_error("Give one graph6 filename");
    std::ifstream input(argv[1]);
    std::string g;
    if (!(input>>g) || g.size()!=34084 || g.substr(0,4)!="~?I?")
        throw std::runtime_error("Expected a headerless order-640 graph6 record");
    int t=0;
    for (int y=1;y<n;++y) for (int x=0;x<y;++x,++t) {
        const int digit=g[4+t/6]-63;
        if (digit<0 || digit>63) throw std::runtime_error("Invalid graph6 digit");
        if ((digit>>(5-t%6))&1)
            neighbors[x][y/64]|=std::uint64_t(1)<<(y%64);
    }
    Mask all;
    all.fill(~std::uint64_t(0));
    extend(all,0,0);
    std::cout<<argv[1]<<" clique counts from size 1 through "<<largest<<"\n";
    for(int i=1;i<=largest;++i) std::cout<<counts[i]<<" ";
    std::cout<<"\nMaximum clique";
    for(int i=0;i<largest;++i) std::cout<<" "<<sample[i];
    std::cout<<"\n";
}

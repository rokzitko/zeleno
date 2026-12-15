#include "../demo.hpp"

int main() {
  for (auto [D,V,U,ed,beta,count,panels] :
       zeleno::read_table<double,double,double,double,double,int,int>("input.dat")) {
    const auto axis = demo::matsubara(D,V,beta,count,panels);
    demo::write(ed,aim::sopt(axis,ed,U));
  }
}

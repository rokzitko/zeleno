#include "../demo.hpp"

int main() {
  for (auto [D,V,U,ed,beta,W,m] :
       zeleno::read_table<double,double,double,double,double,double,int>("input.dat")) {
    const auto axis = demo::real_axis(D,V,beta,W,m);
    demo::write(ed,aim::born(axis,ed,U));
  }
}

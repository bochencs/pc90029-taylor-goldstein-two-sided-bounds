#define main previous_main
#include "verify.cpp"
#undef main

int main(int argc,char **argv){
 if(argc!=5 || fegetround()!=FE_TONEAREST || DBL_MAX_EXP!=1024 || DBL_MIN_EXP!=-1021)return 2;
 const int block=atoi(argv[1]),column=atoi(argv[2]),row=atoi(argv[3]),meshlevel=atoi(argv[4]);
 if(block<1 || block>12 || column<0 || column>=32 || meshlevel<1 || meshlevel>3)return 2;
 const int depth=(column==10 && block>=8 && block<=11)?6:0;
 const int parts=1<<depth,limit=15;
 if(row<0 || row>=parts)return 2;
 target=I(7395)/100000;
 mesh(meshlevel);polynomials();
 for(int piece=0;piece<parts;piece++){
   double speed=(2*(column*parts+piece)+1)/(64.*parts);
   double wave=(2*(block*parts+row)+1)/(32.*parts);
   if(!visit(speed,wave,1./(64*parts),1./(32*parts),depth,limit))return 1;
 }
 if(cover!=((uint64_t)parts<<(2*(limit-depth))) || !(least>0))return 1;
 printf("PASS %d %d %d %d %llu %lld %d %.12g\n",block,column,row,meshlevel,(unsigned long long)cover,count[0]+count[1]+count[2]+count[3]+count[4],deepest,least);
}

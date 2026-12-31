/* mock sample for the 'abs' data set described in the header below: 100 rows, 25 subjects x 4 autoantibodies */
data abs;
  length ab $4;
  input id ab $ age1 age2 response genotype sex munic;
  datalines;
1 ICA 0 2.6 0 0 0 1
1 ICA 2.6 3.4 1 0 0 1
1 IAA 0 4.0 0 0 0 1
1 IAA 4.0 4.8 1 0 0 1
1 IA2A 0 6.7 0 0 0 1
1 IA2A 6.7 7.5 1 0 0 1
1 GADA 0 3.3 0 0 0 1
1 GADA 3.3 4.1 1 0 0 1
2 ICA 0 9 0 1 1 0
2 IAA 0 7.7 0 1 1 0
2 IAA 7.7 8.5 1 1 1 0
2 IA2A 0 4.5 0 1 1 0
2 IA2A 4.5 5.3 1 1 1 0
2 GADA 0 0.6 0 1 1 0
2 GADA 0.6 1.4000000000000001 1 1 1 0
3 ICA 0 0.7 0 0 1 0
3 ICA 0.7 1.5 1 0 1 0
3 IAA 0 2.8 0 0 1 0
3 IAA 2.8 3.6 1 0 1 0
3 IA2A 0 3.9 0 0 1 0
3 IA2A 3.9 4.699999999999999 1 0 1 0
3 GADA 0 0.1 0 0 1 0
3 GADA 0.1 0.9 1 0 1 0
4 ICA 0 7.1 0 0 1 0
4 ICA 7.1 7.8999999999999995 1 0 1 0
4 IAA 0 6.0 0 0 1 0
4 IAA 6.0 6.8 1 0 1 0
4 IA2A 0 4.0 0 0 1 0
4 IA2A 4.0 4.8 1 0 1 0
4 GADA 0 3.7 0 0 1 0
4 GADA 3.7 4.5 1 0 1 0
5 ICA 0 0.5 0 1 1 0
5 ICA 0.5 1.3 1 1 1 0
5 IAA 0 2.2 0 1 1 0
5 IAA 2.2 3.0 1 1 1 0
5 IA2A 0 0.9 0 1 1 0
5 IA2A 0.9 1.7000000000000002 1 1 1 0
5 GADA 0 0.2 0 1 1 0
5 GADA 0.2 1.0 1 1 1 0
6 ICA 0 9 0 0 0 1
6 IAA 0 0.6 1 0 0 1
6 IA2A 0 4.7 0 0 0 1
6 IA2A 4.7 5.5 1 0 0 1
6 GADA 0 9 0 0 0 1
7 ICA 0 9 0 1 1 1
7 IAA 0 6.2 0 1 1 1
7 IAA 6.2 7.0 1 1 1 1
7 IA2A 0 0.6 1 1 1 1
7 GADA 0 0.1 1 1 1 1
8 ICA 0 4.9 0 1 0 0
8 ICA 4.9 5.699999999999999 1 1 0 0
8 IAA 0 0.7999999999999999 1 1 0 0
8 IA2A 0 9 0 1 0 0
8 GADA 0 0.6 1 1 0 0
9 ICA 0 1.8 0 1 1 1
9 ICA 1.8 2.6 1 1 1 1
9 IAA 0 1.2 0 1 1 1
9 IAA 1.2 2.0 1 1 1 1
9 IA2A 0 2.0 0 1 1 1
9 IA2A 2.0 2.8000000000000003 1 1 1 1
9 GADA 0 0.4 1 1 1 1
10 ICA 0 6.7 0 1 1 0
10 ICA 6.7 7.5 1 1 1 0
10 IAA 0 9 0 1 1 0
10 IA2A 0 4.3 0 1 1 0
10 IA2A 4.3 5.1 1 1 1 0
10 GADA 0 8.0 0 1 1 0
10 GADA 8.0 8.799999999999999 1 1 1 0
11 ICA 0 1.2 0 1 0 0
11 ICA 1.2 2.0 1 1 0 0
11 IAA 0 9 0 1 0 0
11 IA2A 0 6.3 0 1 0 0
11 IA2A 6.3 7.1 1 1 0 0
11 GADA 0 9 0 1 0 0
12 ICA 0 5.2 0 1 1 1
12 ICA 5.2 6.0 1 1 1 1
12 IAA 0 9 0 1 1 1
12 IA2A 0 3.4 0 1 1 1
12 IA2A 3.4 4.199999999999999 1 1 1 1
12 GADA 0 3.5 0 1 1 1
12 GADA 3.5 4.3 1 1 1 1
13 ICA 0 8.0 0 0 0 0
13 ICA 8.0 8.799999999999999 1 0 0 0
13 IAA 0 7.0 0 0 0 0
13 IAA 7.0 7.8 1 0 0 0
13 IA2A 0 9 0 0 0 0
13 GADA 0 7.5 0 0 0 0
13 GADA 7.5 8.299999999999999 1 0 0 0
14 ICA 0 2.4 0 0 1 0
14 ICA 2.4 3.2 1 0 1 0
14 IAA 0 4.3 0 0 1 0
14 IAA 4.3 5.1 1 0 1 0
14 IA2A 0 2.8 0 0 1 0
14 IA2A 2.8 3.6 1 0 1 0
14 GADA 0 0.7999999999999999 1 0 1 0
15 ICA 5.4 6.199999999999999 1 1 0 1
15 IAA 7.8 8.6 1 1 0 1
15 IA2A 3.6 4.3999999999999995 1 1 0 1
15 GADA 5.6 6.3999999999999995 1 1 0 1
16 ICA 2.7 3.5 1 1 1 1
  ;
run;


/*************************************************************************

Reference:
Nevalainen et al. (2020)
Frailty modelling under a selective sampling protocol: an application to 
type 1 diabetes related autoantibodies
Submitted

The data is assumed to contain the following variables:

ID 		An identification variable for identifying subjects
AB 		A variable that identifies the autoantibodies (four levels)
AGE1	Lower limit of the interval-censored time to event
AGE2	Upper limit of the interval-censored time to event
RESPONSE indicates whether the autoantibody was negative or positive
GENOTYPE, SEX and MUNIC are binary (0/1) explanatory variables

The data set can contain several rows per individual per autoantibody
corresponding to the times of measurement

*************************************************************************/

* An example frailty model code with three explanatory variables and a piecewise linear log hazard *;

proc nlmixed data = abs (where=(age2>0 and munic ne .));
  parms a1 = -7.4  b11 = 0.29  b21 = 0.069 b31 = 0.0042
        a2 = -8.0  b12 = 0.19  b22 = 0.055 b32 = 0.0052 
        a3 = -9.01 b13 = 0.09  b23 = 0.098 b33 = 0.0052 
        a4 = -7.6  b14 = 0.04  b24 = 0.075 b34 = 0.0029
		_grisk1 = 0.614 _grisk2 = 0.416 _grisk3 = 0.91  _grisk4 = 0.59
        _sex1   = -0.1  _sex2   = -0.31 _sex3   = -0.21 _sex4 = -0.51
        _munic1 = 0.4  _munic2 = 0.12  _munic3 = 0.12  _munic4 = 0.19;

  *** Linear predictors ***;
  eta1 = _grisk1*genotype + _sex1*sex + _munic1*munic;
  eta2 = _grisk2*genotype + _sex2*sex + _munic2*munic;
  eta3 = _grisk3*genotype + _sex3*sex + _munic3*munic;
  eta4 = _grisk4*genotype + _sex4*sex + _munic4*munic;
  *** The part of the integral which lies in the interval (0,2) ***;
  lim1l = min(age1,2);
  lim1u = min(age2,2);
  if ab = "ICA"  then int1 = exp(a1+b11*lim1u)/b11 - exp(a1+b11*lim1l)/b11;
  if ab = "IAA"  then int1 = exp(a2+b12*lim1u)/b12 - exp(a2+b12*lim1l)/b12;
  if ab = "IA2A" then int1 = exp(a3+b13*lim1u)/b13 - exp(a3+b13*lim1l)/b13;
  if ab = "GADA" then int1 = exp(a4+b14*lim1u)/b14 - exp(a4+b14*lim1l)/b14;
  *** The part of the integral which lies in the interval (2,4) ***;
  lim2l = max(2,min(age1,4));
  lim2u = max(2,min(age2,4));
  if ab = "ICA"  then int2 = exp(a1+b11*lim2u+b21*(lim2u-2))/(b11+b21) - exp(a1+b11*lim2l+b21*(lim2l-2))/(b11+b21);
  if ab = "IAA"  then int2 = exp(a2+b12*lim2u+b22*(lim2u-2))/(b12+b22) - exp(a2+b12*lim2l+b22*(lim2l-2))/(b12+b22);
  if ab = "IA2A" then int2 = exp(a3+b13*lim2u+b23*(lim2u-2))/(b13+b23) - exp(a3+b13*lim2l+b23*(lim2l-2))/(b13+b23);
  if ab = "GADA" then int2 = exp(a4+b14*lim2u+b24*(lim2u-2))/(b14+b24) - exp(a4+b14*lim2l+b24*(lim2l-2))/(b14+b24);
  *** Remaining part of the integral ***;
  lim3l = max(4,age1);
  lim3u = max(4,age2);
  if ab = "ICA" then int3 = exp(a1+b11*lim3u+b21*(lim3u-2)+b31*(lim3u-4))/(b11+b21+b31)
                          - exp(a1+b11*lim3l+b21*(lim3l-2)+b31*(lim3l-4))/(b11+b21+b31);
  if ab = "IAA" then int3 = exp(a2+b12*lim3u+b22*(lim3u-2)+b32*(lim3u-4))/(b12+b22+b32)
                          - exp(a2+b12*lim3l+b22*(lim3l-2)+b32*(lim3l-4))/(b12+b22+b32);
  if ab = "IA2A" then int3= exp(a3+b13*lim3u+b23*(lim3u-2)+b33*(lim3u-4))/(b13+b23+b33)
                          - exp(a3+b13*lim3l+b23*(lim3l-2)+b33*(lim3l-4))/(b13+b23+b33);
  if ab = "GADA" then int3= exp(a4+b14*lim3u+b24*(lim3u-2)+b34*(lim3u-4))/(b14+b24+b34)
                          - exp(a4+b14*lim3l+b24*(lim3l-2)+b34*(lim3l-4))/(b14+b24+b34);

  if ab = "ICA"  then pi = exp(-(int1+int2+int3)*exp(eta1+u1));
  if ab = "IAA"  then pi = exp(-(int1+int2+int3)*exp(eta2+(3-g2-g3)*u1)); * have checked that they are all positive *;
  if ab = "IA2A" then pi = exp(-(int1+int2+int3)*exp(eta3+g2*u1));
  if ab = "GADA" then pi = exp(-(int1+int2+int3)*exp(eta4+g3*u1));

  ll = response*log(1-pi)+(1-response)*log(pi);

  random u1 ~ normal(0,exp(var)) subject = id;
  model response ~ general(ll);

  * Tests for differential associations *;
  contrast "sex heterogeneity" _sex2-_sex1, _sex3-_sex1, _sex4-_sex1;
  contrast "grisk heterogeneity" _grisk2-_grisk1, _grisk3-_grisk1, _grisk4-_grisk1;
  contrast "munic heterogeneity" _munic2-_munic1, _munic3-_munic1, _munic4-_munic1;
run;

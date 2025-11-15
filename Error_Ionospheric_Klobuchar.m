function dR_Error_Ionsphere=Error_Ionospheric_Klobuchar(Pos_Rcv,Pos_SV,Alpha,Beta,GPS_Time)
GPS_Rcv = ecef2lla(Pos_Rcv);
Lat=GPS_Rcv(1)/pi;Lon=GPS_Rcv(2)/pi;
S=size(Pos_SV);
m=S(1);n=S(2);
for i=1:m
[El,A0]=Calc_Azimuth_Elevation(Pos_Rcv,Pos_SV(i,:));
E(i)=El/pi;                                            
A(i)=A0;                                               
Psi(i)=0.0137/(E(i)+.11)-0.022;     
Phi_L(i)=Lat+Psi(i)*cos(A(i));                      
if Phi_L(i)>0.416
    Phi_L(i)=0.416;
elseif Phi_L(i)<-0.416
    Phi_L(i)=-0.416;
end
Lambda_L(i)=Lon+(Psi(i)*sin(A(i))/cos(Phi_L(i)*pi)); 
Phi_m(i)=Phi_L(i)+0.064*cos((Lambda_L(i)-1.617)*pi);
t(i)=4.23*10^4*Lambda_L(i)+GPS_Time;               
if t(i)>86400
    t(i)=t(i)-86400;
elseif t(i)<0
    t(i)=t(i)+86400;
end
F(i)=1+16*(.53-E(i)^3);
Per(i)=Beta(1)+Beta(2)*Phi_m(i)+Beta(3)*Phi_m(i)^2+Beta(4)*Phi_m(i)^3;
if Per(i) <72000                                     
    Per(i)=72000;
end
x(i)=2*pi*(t(i)-50400)/Per(i);                       
AMP(i)=Alpha(1)+Alpha(2)*Phi_m(i)+Alpha(3)*Phi_m(i)^2+Alpha(4)*Phi_m(i)^3;
if AMP(i)<0 
    AMP(i)=0;
end
if abs(x(i))>1.57
    T_iono(i)=F(i)*5*10^(-9);
else
    T_iono(i)=F(i)*(5*10^(-9)+AMP(i)*(1-x(i)^2/2+x(i)^4/4));
end
end
C=299792458;
dR_Error_Ionsphere=T_iono'*C;

clc;clear all;close all; %#ok<*CLALL>
format long g;
C=299792458;             % Speed of light
F=-4.442807633*10^(-10); % SV clock Relativistic Correction 
T_amb=20;                % Ambient Temperature degree celcius
P_amb=101;               % Ambient Pressure kPa
P_vap=.86;               % Vapour Pressure kPa
%% GPS Data
% load gps_data.mat;  %ephemeris_data.mat,pseudo_ranges.mat,error_coefficients_clock.mat,error_coefficients_iono.mat
ephemeris_data = load('ephemeris_data_row.dat');
load pseudo_ranges.dat;
gpsephemNovaTel = load ('gpsephemNovaTel_1.dat');
ID_NovaTel = gpsephemNovaTel(:,2);

ID_ephm = ephemeris_data(:,17);
ID_psr = pseudo_ranges(:,3);

[ID_Common_ephem_range,ia1,ib1] = intersect(ID_ephm(:,:) , ID_NovaTel(:,:));
ephemeris_data = ephemeris_data(ia1,:);

[ID_Common_ephem_NovaTel,ia,ib] = intersect(ID_psr(:,:) , ID_NovaTel(:,:));
pseudo_ranges = pseudo_ranges(ia,:);

GPS_Time=pseudo_ranges(1,1)/1000.0 ;
Rho_0=pseudo_ranges(:,2);%+1e6*ones(1,6);%Rho_0Unit_Mtrix(2) = Rho_0(2) + 5e4;
% Rho_0(8) = 0.0;
A=ephemeris_data(:,2).^2;% SV orbit Semi-major Axis
ec=ephemeris_data(:,3);  % SV orbit Eccentricity
% Alpha=error_coefficients_iono(1:4);
% Beta=error_coefficients_iono(5:8); 

Toc = gpsephemNovaTel(:,26);              
Tgd = gpsephemNovaTel(:,27);
af  = gpsephemNovaTel(:,28:29);
Ttr = GPS_Time-Rho_0./C;                                                             
%% SV Position Computation

[Pos_SV,Vel_SV,Orbit_parameter,t]=SV_Ephemeris_Model(GPS_Time,ephemeris_data,Rho_0,ID_ephm,ID_psr);
E=Orbit_parameter(10,:);  % Eccentricity Anomaly (rad)
color=['k','b','r','g','c','m','ko'];% Orbit Plotting Colors
Plot_SV_Orbit(Orbit_parameter,color)
zer = 0;%zeros(length(Pos_SV),1);
plot3( Pos_SV(:,1), Pos_SV(:,2), Pos_SV(:,3),'ro','linewidth',2);grid on;shg;
plot3( Pos_SV(:,1), Pos_SV(:,2), Pos_SV(:,3),'k*','linewidth',2);grid on;shg;
%% Receiver Position Computation
Xu=0;Yu=0;Zu=0;
Pos_Rcv=[Xu Yu Zu];% Initial Guuess of Rcv Position
Iter=1;
Pos_Rcv_N{Iter}=Pos_Rcv;  
pos=ecef2lla(Pos_Rcv_N{Iter});
lat=pos(1);long=pos(2);alt=pos(3);
B1= 10;Error=2;
dR_Error_SV_Clock_Offset=Error_SV_Clock_Offset(af,Ttr,Toc);            
dR_Error_SV_Clock_Rel=Error_SV_Clock_Relativistic(F,ec,A,E,Tgd);        

for l = 1 : length(ID_psr)
%    dR_Error_Ionsphere      = Error_Ionospheric_Klobuchar(Pos_Rcv_N{Iter},Pos_SV,Alpha,Beta,GPS_Time);
%    dR_Error_Tropsphere     = Error_Tropospheric_Hopfield(T_amb,P_amb,P_vap,Pos_Rcv_N{Iter},Pos_SV);
    Rho = Rho_0+dR_Error_SV_Clock_Rel+dR_Error_SV_Clock_Offset ;%+dR_Error_Tropsphere';%+dR_Error_Ionsphere;
    [G0,Delta_X0,Pos_Rcv_New,B0,D] = Gen_G_DX_XYZ_B(Pos_SV,Pos_Rcv_N{Iter},Rho);
    Iter=Iter+1;
    G{Iter} = G0;
    Delta_X{Iter} = Delta_X0;
    B(Iter) = B0;
    Pos_Rcv_N{Iter} = Pos_Rcv_New;
    pos = ecef2lla(Pos_Rcv_N{Iter});
    lat  = pos(1);
    long = pos(2);
    alt  = pos(3);
%     DIS(Iter,:)=[Iter-1 pos];
    Error=norm(Delta_X0(1:4));
    if Error < B1
        break;
    end
end
Pos_Rcv_lla =[lat long alt]; 
disp(Pos_Rcv_lla)
Pos_Rcv_ecef = Pos_Rcv_N{end};
ref = [1552488.40679844          5083540.18874282          3514423.81303215];
plot3(Pos_Rcv_ecef(1),Pos_Rcv_ecef(2),Pos_Rcv_ecef(3),'r*','linewidth',4);
plot3(ref(1),ref(2),ref(3),'k*','linewidth',2);
a = Pos_Rcv_N{Iter};
plot3(Pos_SV(:,1),Pos_SV(:,2),Pos_SV(:,3),'*');grid on;
for i=1:length(Pos_SV)
    [Elevation(i),Azimuth(i)]=Calc_Azimuth_Elevation(Pos_Rcv_New,Pos_SV(i,:)); %#ok<*SAGROW>
    Elevation(i)=Elevation(i)*180/pi;
    Azimuth(i)=Azimuth(i)*180/pi;
end
disp(['      ','SV Elevations','        ', 'SV Azimuths']);
disp([Elevation' Azimuth']);
%% Plot Iteration Parameters
for i=1:Iter-1
    a=Delta_X{i+1};
    dx1(i)=a(1);
    dx2(i)=a(2);
    dx3(i)=a(3);
    
    de(i)=sqrt(a(1)^2+a(2)^2+a(3)^2);
end
figure(2);
subplot(3,1,1);plot(dx1,'.-');grid on;ylabel('\DeltaX (m)','fontsize',14);title('Covariance Solution','fontsize',14);hold on;
subplot(3,1,2);plot(dx2,'.-');grid on;ylabel('\DeltaY (m)','fontsize',14);
subplot(3,1,3);plot(dx3,'.-');grid on;ylabel('\DeltaZ (m)','fontsize',14);xlabel('Iteration','fontsize',14)
figure(3);
plot(de,'.-');grid on;xlabel('Iteration','fontsize',14);ylabel('Norm Error (m)','fontsize',14);title('GPS Error Position','fontsize',14);
for i=1:Iter
    Pos_R=Pos_Rcv_N{i};
    x1(i)=Pos_R(1);
    x2(i)=Pos_R(2);
    x3(i)=Pos_R(3);
end

lla1 = ecef2lla ([x1',x2',x3']);
figure(4);
subplot(3,1,1);plot(x1,'.-');grid on;ylabel('X (m)','fontsize',14);title('GPS Receiver Postion','fontsize',14);hold on;
subplot(3,1,2);plot(x2,'.-');grid on;ylabel('Y (m)','fontsize',14);
subplot(3,1,3);plot(x3,'.-');grid on;ylabel('Z (m)','fontsize',14);xlabel('Iteration','fontsize',14)
%%
iterconverge = 6;
lla1 = lla1(iterconverge:end,:);
figure(40);
subplot(3,1,1);plot(lla1(:,1),'ro-');grid on;ylabel('X (m)','fontsize',14);title('GPS Reciever Postion','fontsize',14);hold on;
subplot(3,1,2);plot(lla1(:,2),'ro-');grid on;ylabel('Y (m)','fontsize',14);
subplot(3,1,3);plot(lla1(:,3),'ro-');grid on;ylabel('Z (m)','fontsize',14);xlabel('Iteration','fontsize',14)
%%
figure(5)
plot(B(2:end)/299792458*1e9,'.-');grid on;xlabel('Iteration','fontsize',14);ylabel('GPS Reciever Clock Bias (nano sec)','fontsize',14);title('GPS Reciever Clock Bias','fontsize',14);
G0=G{Iter};
GTG=(G0'*G0);
V=inv(GTG);
GDOP=sqrt(trace(V));
PDOP=sqrt(V(1,1)+V(2,2)+V(3,3));
HDOP=sqrt(V(1,1)+V(2,2));
VDOP=sqrt(V(3,3));
TDOP=sqrt(V(4,4));
DOPs=['GDOP','   ', 'PDOP','   ', 'HDOP','   ', 'VDOP','   ', 'TDOP'];
DOPv=[GDOP, PDOP, HDOP,VDOP, TDOP];
disp(DOPs);disp(DOPv);

%%
ddd = [Pos_SV(:,:) - Pos_R(1,:)];
for i = 1:length(Rho)
    dMatrix_L(i,1)  = Rho(i) - norm(ddd(i,:));
end

G = G{end};
disp(dMatrix_L);
temp1 = G*Delta_X0;

PseudoResidual = dMatrix_L - temp1;
R = PseudoResidual;
SSE1 = 0;
Weight = eye(length(Rho));
Weight(1,1) = 1;
for i = 1:length(Rho)
    SSE1 = SSE1 + (R(i) * Weight(i,i) * R(i));
end
  
Tx = sqrt(SSE1 / (length(Rho) - 4));

if (Tx > 1e8)
    Tx = 0;
end
S = eye(length(Rho)) - G*inv((G'*Weight)*G)*(G'*Weight);
 wIndex = 0;
if (Tx >= 10)
    if (length(Rho) > 5)
        wMax = 0;
        wIndex = 0;
        for i=1:6
            w(i) = (R(i)*Weight(i,i)*R(i))/(S(i,i) + 1e-6);
            if (w(i) >= wMax)
                wMax = w(i);
                wIndex = i;
            end
        end
    end
end
disp(wIndex);
%% Estimated Position
disp(Pos_Rcv_ecef)
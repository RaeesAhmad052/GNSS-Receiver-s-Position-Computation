function Plot_SV_Orbit(Orbit_parameter,color)
[m,n]=size(Orbit_parameter);
A=Orbit_parameter(1,:);
ec=Orbit_parameter(2,:);
Inc=Orbit_parameter(3,:);
Omega=Orbit_parameter(4,:);
Nu=0:2*pi/100:2*pi;
for i=1:n
    ii=num2str(i);
    r=A(i)*(1-ec(i)^2)./(1+ec(i).*cos(Nu));
    x = r.*cos(Nu);
    y = r.*sin(Nu);
    xs=x.*cos(Omega(i))-y.*cos(Inc(i)).*sin(Omega(i));
    ys=x.*sin(Omega(i))+y.*cos(Inc(i)).*cos(Omega(i));
    zs=y.*sin(Inc(i));
    hold on;plot3(xs,ys,zs,'-','Linestyle','-');hold on;
end
R=6378137;Rp=6367435.68;
hold on;plot3([0,2*R],[0 0],[0 0],'k','Linewidth',2);hold on;
hold on;plot3([0 0],[0,2*R],[0 0],'k','Linewidth',2);hold on;
hold on;plot3([0 0],[0 0],[0,2*R],'k','Linewidth',2);hold on;
xlabel('X (m)','fontsize',14);ylabel('Y (m)','fontsize',14);
zlabel('Z (m)','fontsize',14);
ellipsoid(0,0,0,R,R,Rp,30);%colormap(gray);
az=120;el=30;view(az,el);
%plot the result of graphene with 1 orbital and consider up to 3 neighbours
N=2000; %points of both dimention
N0=floor(N/2); %midpoint
E1=zeros(2*N0+1);
E2=zeros(2*N0+1);
dka=5/N;
e=0;
t=2.7;
t2=0.2*t;
t3=0.025*t;
f=0;
uka=zeros(2*N0+1,1);

for i=-N0:N0
    kxa=i*dka;
    uka(N0+i+1)=kxa;
    for j=-N0:N0
        kya=j*dka;
        f=2*cos(kya*sqrt(3))+4*cos(3/2*kxa)*cos(sqrt(3)/2*kya);
        HAB=t*(exp(-1i*kxa)+2*exp(1i*kxa/2)*cos(kya*sqrt(3)/2))+t3*(exp(2*1i*kxa)+2*exp(-1i*kxa)*cos(kya*sqrt(3)));
        E1(N0+i+1,N0+j+1)=e+t2*f+sqrt(HAB*conj(HAB));
        E2(N0+i+1,N0+j+1)=e+t2*f-sqrt(HAB*conj(HAB));
    end
end

surf(uka,uka,E1);
hold on
grid on
surf(uka,uka,E2);
shading interp
hold off
colorbar;
box on
view(140,16);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
xlabel('k_{x}a_{0}','FontSize',22);
ylabel('k_{y}a_{0}','FontSize',22);
zlabel('E (eV)','FontSize',22);
title('Graphene','FontSize',24);
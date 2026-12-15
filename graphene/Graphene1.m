%plot the result of graphene with 1 orbital and consider up to 2 neighbours
N=200; %points of both dimention
N0=floor(N/2); %midpoint
E1=zeros(2*N0+1);
E2=zeros(2*N0+1);
dka=5/N;
e=0;
t=2.7;
t2=0.2*t;
f=0;
uka=zeros(2*N0+1,1);

for i=-N0:N0
    kxa=i*dka;
    uka(N0+i+1)=kxa;
    for j=-N0:N0
        kya=j*dka;
        f=2*cos(kya*sqrt(3))+4*cos(3/2*kxa)*cos(sqrt(3)/2*kya);
        E1(N0+i+1,N0+j+1)=e+t2*f+t*sqrt(3+f);
        E2(N0+i+1,N0+j+1)=e+t2*f-t*sqrt(3+f);
    end
end

surf(uka,uka,E1);
hold on
surf(uka,uka,E2);
shading interp
hold off
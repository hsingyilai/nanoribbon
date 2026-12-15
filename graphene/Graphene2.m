%plot the result of graphene with 4 orbital
%plotting details
N=100; %points of each part
Esp2=zeros(3*N+1,6);
Epz=zeros(3*N+1,2);

%parameters
es=-8.7;
ep=0;
Hsso=-6.7;
Hspo=5.5;
Hppo=5.1;
Hppp=-3.1;
H=zeros(6);
Sspo=-0.1;
Ssso=0.2;
Sppo=-0.15;
Sppp=0.12;
S=zeros(6);
Hpz=zeros(2);
Spz=zeros(2);

%set the wave vector
ka=zeros(3*N+1,2);
for i=1:N
    ka(i,1)=(i-1)/N/3/sqrt(3)*2*2*pi;
end
ka(N+1,1)=1/3/sqrt(3)*2*2*pi;
for i=N+2:2*N+1
    ka(i,1)=ka(N+1,1)-(i-N-1)/N/4*4*pi/3/sqrt(3);
    ka(i,2)=(i-N-1)/N*pi/3;
end
for i=2*N+2:3*N+1
    ka(i,1)=ka(2*N+1,1)-ka(2*N+1,1)*(i-2*N-2)/(N-1);
    ka(i,2)=ka(2*N+1,2)-ka(2*N+1,2)*(i-2*N-2)/(N-1);
end 

%solve Hamitionian
for j=1:3*N+1
    %sp2 orbitals
    H(1,1)=es;
    H(4,4)=es;
    H(2,2)=ep;
    H(3,3)=ep;
    H(5,5)=ep;
    H(6,6)=ep;
    H(1,4)=Hsso*(exp(-1i*ka(j,2))+2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1)));
    H(1,5)=sqrt(3)*Hspo*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1));
    H(1,6)=Hspo*(exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1))-exp(-1i*ka(j,2)));
    H(2,4)=-sqrt(3)*Hspo*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1));
    H(2,5)=Hppp*(exp(-1i*ka(j,2))+1/2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1)))+Hppo*3/2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1));
    H(2,6)=sqrt(3)/2*Hppo*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1))-sqrt(3)/2*Hppp*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1));
    H(3,4)=-Hspo*(exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1))-exp(-1i*ka(j,2)));
    H(3,5)=sqrt(3)/2*(Hppo*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1))-Hppp*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1)));
    H(3,6)=Hppo*(1/2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1))+exp(-1i*ka(j,2)))+Hppp*3/2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1));
    for i=1:6
        S(i,i)=1;
    end
    S(1,4)=Ssso*(exp(-1i*ka(j,2))+2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1)));
    S(1,5)=sqrt(3)*Sspo*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1));
    S(1,6)=Sspo*(exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1))-exp(-1i*ka(j,2)));
    S(2,4)=-sqrt(3)*Sspo*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1));
    S(2,5)=Sppp*(exp(-1i*ka(j,2))+1/2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1)))+Sppo*3/2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1));
    S(2,6)=sqrt(3)/2*Sppo*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1))-sqrt(3)/2*Sppp*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1));
    S(3,4)=-Sspo*(exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1))-exp(-1i*ka(j,2)));
    S(3,5)=sqrt(3)/2*(Sppo*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1))-Sppp*1i*exp(1i/2*ka(j,2))*sin(sqrt(3)/2*ka(j,1)));
    S(3,6)=Sppo*(1/2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1))+exp(-1i*ka(j,2)))+Sppp*3/2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1));
    for i=2:6
        for m=1:i-1
            H(i,m)=conj(H(m,i));
            S(i,m)=conj(S(m,i));
        end
    end
    e=eig(H,S);
    Esp2(j,:)=e';
    %pz orbitals
    Hpz(1,1)=ep;
    Hpz(2,2)=ep;
    Hpz(1,2)=Hppp*(exp(-1i*ka(j,2))+2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1)));
    Hpz(2,1)=conj(Hpz(1,2));
    Spz(1,1)=1;
    Spz(2,2)=1;
    Spz(1,2)=Sppp*(exp(-1i*ka(j,2))+2*exp(1i/2*ka(j,2))*cos(sqrt(3)/2*ka(j,1)));
    Spz(2,1)=conj(Spz(1,2));
    e=eig(Hpz,Spz);
    Epz(j,:)=e';
end
E=[Esp2,Epz];

hold on
for i=1:6
    plot(E(:,i),'-b','LineWidth',1.5);
end
for i=7:8
    plot(E(:,i),'-r','LineWidth',1.5);
end
axis([-inf,inf,-inf,inf]);
hold off
box on
xticks([1,N+1,2*N+1,3*N+1]);
xticklabels({'\Gamma','K','M','\Gamma'});
ax=gca;
set(ax, 'XGrid', 'on','FontSize',20,'LineWidth',1.5);
title('Graphene','FontSize', 24);
ylabel('E (eV)','FontSize',22);
ax.GridColor='k';
ax.GridLineStyle='--';
ax.GridAlpha=1;
%zigzag type nano ribbon with N=even
%set parameters
N=20;
ep=0;
t=-3;
Nka=200;
uka=linspace(0,pi/sqrt(3),Nka);
E=zeros(2*N,Nka);

%construct Hamitonian
H=zeros(2*N,2*N);
for j=1:Nka
    ka=uka(j);
    for i=1:2*N
        H(i,i)=ep;
    end
    for i=1:(N-2)/2
        H(2*i,2*i+1)=t;
        H(N-1+2*i,N+2*i)=t;
        H(2*i+1,2*i)=t;
        H(N+2*i,N-1+2*i)=t;
    end
    H(2*N-1,2*N)=t;
    H(2*N,2*N-1)=t;
    for i=1:N
        H(i,i+N)=2*t*cos(sqrt(3)/2*ka);
        H(N+i,i)=2*t*cos(sqrt(3)/2*ka);
    end
    %solve for eigen energies
    E(:,j)=eig(H);
end

%plot energy bands
hold on
for i=1:2*N
    plot (uka,E(i,:),'-k');
end
hold off
box on
axis([-inf,inf,-10,10]);
xticks([0,pi/sqrt(3)]);
xticklabels({'0','\pi/3^{0.5}'});
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('Zigzag','FontSize',24);
xlabel('ka_{0}','FontSize',22');
ylabel('E (eV)','FontSize',22');
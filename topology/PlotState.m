%animation of varying k in 13 aGNR, plot the states
%parameter
t=-2.7;
N=100; %points of ka
uka=linspace(0.01,pi/3-0.01,N);

%key in centers
centers=zeros(17,2);
for i=1:6
    centers(i,:)=[-1.5,(4-i)*sqrt(3)-sqrt(3)/2];
end
for i=7:11
    centers(i,:)=[0,(9-i)*sqrt(3)];
end
for i=12:17
    centers(i,:)=[1.5,(15-i)*sqrt(3)-sqrt(3)/2];
end

%key in positions of each atom
positions=zeros(26,2);
for i=1:13
    positions(i,:)=[-0.5-0.5*mod(i,2),(7-i)*sqrt(3)/2];
    positions(13+i,:)=[0.5+0.5*mod(i,2),(7-i)*sqrt(3)/2];
end

figure('Position', [1300 300 500 700]);
for k=1:N
    %construct Hamiltonian
    H=zeros(26);
    ka=uka(k);
    for j=1:13
        i=2*j-1;
        if i~=13
            H(i,i+1)=t*exp(1i/2*ka);
            H(i+1,i)=conj(H(i,i+1));
        end
    end
    for j=1:12
        i=2*j+1;
        H(i,i-1)=t*exp(1i/2*ka);
        H(i-1,i)=conj(H(i,i-1));
    end
    for j=1:6
        i=2*j+13;
        H(i,i-13)=t*exp(-1i*ka);
        H(i-13,i)=conj(H(i,i-13));
    end
    for j=1:7
        i=2*j-1;
        H(i,i+13)=t*exp(-1i*ka);
        H(i+13,i)=conj(H(i,i+13));
    end
    [V,~]=eig(H);
    
    %animate
    A=sum(abs(V(:,1)).^2);
    phi1=angle(V(1,1));
    color=[0.5,0,0.5];
    %     plot(positions(1,1),positions(1,2),'ok','MarkerSize',abs(V(1,1))^2/A*200,'MarkerFaceColor',color);
    %     armchairhexagon(centers);
    %     hold on
    %     for i=2:26
    %         Vr=exp(-1i*phi1)*V(i,1);
    %         phi=angle(Vr);
    %         color=[0.5+phi/2/pi,0,0.5-phi/2/pi];
    %         plot(positions(i,1),positions(i,2),'ok','MarkerSize',abs(V(i,1))^2/A*200,'MarkerFaceColor',color);
    %     end
    %     hold off
    plot(angle(V(:,1))-phi1);
    axis([-inf,inf,-2*pi,2*pi]);
    getframe;
end
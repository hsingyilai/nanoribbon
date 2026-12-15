%pratice of Kaxiras's textbook
%parameters
es=-8;
ep=0;
Vss=-2;
Vppo=2.2;
Vppp=-1.8;
Vsp=-4.2;
a=1;

%calculate energy band
N=100;
dk=1/N*pi/a;
uk=zeros(4*N+1,1); %used to save k
ue=zeros(4*N+1,4); %used to save eignenergy
uV=zeros(4*N+1,4,4); %used to save eignvector
uline=zeros(3,4); %used to draw vertical line

%first part
for i=1:N
    k=[(N+1-i)*dk,0];
    uk(i)=(i-1)*dk;
    [H] = HamitoniantwoDsc(es,ep,Vss,Vppo,Vppp,Vsp,k,a);
    [uV(i,:,:),e]=eig(H);
    for j=1:4
        ue(i,j)=e(j,j);
    end
end

%second part
for i=1:N
    k(:)=(i-1)*dk;
    uk(N+i)=(N+i-1)*dk;
    [H] = HamitoniantwoDsc(es,ep,Vss,Vppo,Vppp,Vsp,k,a);
    [uV(N+i,:,:),e]=eig(H);
    for j=1:4
        ue(N+i,j)=e(j,j);
    end
end

%third part
for i=1:N
    k=[pi/a,(N+1-i)*dk];
    uk(2*N+i)=(2*N+i-1)*dk;
    [H] = HamitoniantwoDsc(es,ep,Vss,Vppo,Vppp,Vsp,k,a);
    [uV(2*N+i,:,:),e]=eig(H);
    for j=1:4
        ue(2*N+i,j)=e(j,j);
    end
end

%fourth part
for i=1:N+1
    k=[(N+1-i)*dk,0];
    uk(3*N+i)=(3*N+i-1)*dk;
    [H] = HamitoniantwoDsc(es,ep,Vss,Vppo,Vppp,Vsp,k,a);
    [uV(3*N+i,:,:),e]=eig(H);
    for j=1:4
        ue(3*N+i,j)=e(j,j);
    end
end

uline(1,1:2)=N*dk;
uline(2,1:2)=2*N*dk;
uline(3,1:2)=3*N*dk;
uline(:,3)=-24;
uline(:,4)=12;
hold on
plot(uk,ue(:,1));
plot(uk,ue(:,2));
plot(uk,ue(:,3));
plot(uk,ue(:,4));
axis([-inf,inf,-24,12]);
box on
line([uline(1,1),uline(1,2)],[uline(1,3),uline(1,4)],'Color','k');
line([uline(2,1),uline(2,2)],[uline(2,3),uline(2,4)],'Color','k');
line([uline(3,1),uline(3,2)],[uline(3,3),uline(3,4)],'Color','k');
hold off
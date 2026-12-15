%let the hydrogen tilt an angle and interact with pz orbital
%set parameters
N=30; %number of cell
t=-3; %HCCppp
s=7.3; %HCHspo
eC=0; %ECp
eH=-0.5; %EHs
q=10*pi/180;

%construct Hamitonian
H=zeros(37*2+(N-2)*30);
set1=[9,10;9,13;11,10;11,15;14,13;14,15;14,40;16,15;16,17;16,23;18,17;18,19;18,25;20,19;20,21;20,27;22,21;22,29;24,23;24,25;24,47;26,25;26,27;26,49;28,27;28,29;28,51;30,29;30,31;30,34;32,31;32,36;35,34;35,36;35,61];
set2=[1,10;2,11;3,17;4,19;5,21;6,22;7,31;8,9;33,32;12,13;37,36];
set3=[2,3;2,6;4,3;4,8;4,-14;7,6;7,8;7,33;9,8;9,10;9,16;11,10;11,12;11,18;13,12;13,14;13,20;15,14;15,22;15,-3;17,16;17,18;17,40;19,18;19,20;19,42;21,20;21,22;21,44;23,22;23,27;23,24;25,24;25,29;28,27;28,29;28,54];
set4=[1,2;5,6;26,25;30,29];
set5=[2,3;2,6;4,3;4,8;4,-14;7,6;7,8;9,8;9,10;9,16;11,10;11,12;11,18;13,12;13,14;13,20;15,14;15,22;15,-3;17,16;17,18;19,18;19,20;21,20;21,22;23,22;23,24;23,27;25,24;25,29;28,27;28,29];
set6=[1,2;5,6;31,7;32,16;26,25;33,17;34,19;35,21;36,27;37,28;30,29];
set7=[9:11,13:32,34:36];
set8=[1:7,8,12,33,37];
set9=[2:4,6:25,27:29];
set10=[1,5,26,30];
set11=[1,5,26,30:37];

%part1
for m=1:35
    i=set1(m,1);
    j=set1(m,2);
    H(i,j)=t;
    H(j,i)=t;
end
for m=1:11
    i=set2(m,1);
    j=set2(m,2);
    H(i,j)=s*sin(q);
    H(j,i)=s*sin(q);
end
for m=1:26
    i=set7(m);
    H(i,i)=eC;
end
for m=1:11
    i=set8(m);
    H(i,i)=eH;
end

%part2
for n=2:N-1
    for m=1:37
        i=37+(n-2)*30+set3(m,1);
        j=37+(n-2)*30+set3(m,2);
        H(i,j)=t;
        H(j,i)=t;
    end
    for m=1:4
        i=37+(n-2)*30+set4(m,1);
        j=37+(n-2)*30+set4(m,2);
        H(i,j)=s*sin(q);
        H(j,i)=s*sin(q);
    end
    for m=1:26
        i=37+(n-2)*30+set9(m);
        H(i,i)=eC;
    end
    for m=1:4
        i=37+(n-2)*30+set10(m);
        H(i,i)=eH;
    end
end

%part3
for m=1:32
    i=37+(N-2)*30+set5(m,1);
    j=37+(N-2)*30+set5(m,2);
    H(i,j)=t;
    H(j,i)=t;
end
for m=1:11
    i=37+(N-2)*30+set6(m,1);
    j=37+(N-2)*30+set6(m,2);
    H(i,j)=s*sin(q);
    H(j,i)=s*sin(q);
end
for m=1:26
    i=37+(N-2)*30+set9(m);
    H(i,i)=eC;
end
for m=1:11
    i=37+(N-2)*30+set11(m);
    H(i,i)=eH;
end

[eignV,D]=eig(H);

E=zeros(2*37+30*(N-2),1);
for i=1:2*37+30*(N-2)
    E(i)=D(i,i);
end

% plot energy levels
figure;
hold on
for i=1:2*37+30*(N-2)
    plot([0,1],[E(i),E(i)],'r-');
end
hold off
box on
axis([-inf,inf,-inf,inf]);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('TiltH','FontSize',24);
ylabel('E (eV)','FontSize',22');

%plot DOS on hexagons
%assign center for each hexagon
centers=zeros(11*(N-1)+5,2);
centers(1,:)=[-1.5,5*sqrt(3)/2];
for i=2:5
    centers(i,:)=[0,(4-i)*sqrt(3)];
end
for i=6:10
    centers(i,:)=[1.5,(7.5-i)*sqrt(3)];
end
centers(11,:)=[3,-2*sqrt(3)];
for i=2:N-1
    centers(11*(i-1)+1:11*(i-1)+11,:)=centers(1:11,:)+[3*(i-1),0];
end
centers(11*(N-1)+1,:)=[(N-1)*3-1.5,5*sqrt(3)/2];
for i=2:4
    centers(11*(N-1)+i,:)=[(N-1)*3,(3-i)*sqrt(3)];
end
centers(11*(N-1)+5,:)=[(N-1)*3+1.5,-5*sqrt(3)/2];

%assign position for each atom
r=zeros(37*2+(N-2)*30,2);
%part1
b=0.77*cos(q);
r(1,:)=[-2.5-b*sqrt(3)/2,5*sqrt(3)/2];
r(2,:)=[-2-b/2,4*sqrt(3)/2-b*sqrt(3)/2];
r(3,:)=[-1-b,2*sqrt(3)/2];
r(4,:)=[-1-b,0];
r(5,:)=[-1-b,-2*sqrt(3)/2];
r(6,:)=[-0.5-b/2,-3*sqrt(3)/2-b*sqrt(3)/2];
r(7,:)=[0.5-b,-5*sqrt(3)/2];
for i=31:37
    r(37+(N-2)*30+i,1)=1.5*(N-1)+(1.5*(N-1)-r(38-i,1));
    r(37+(N-2)*30+i,2)=-r(38-i,2);
end
for n=1:N
    r(7+(n-1)*30+1,:)=[3*(n-1)-2-b/2,6*sqrt(3)/2+b*sqrt(3)/2];
    for j=2:4
        r(7+(n-1)*30+j,:)=[3*(n-1)-2-0.5*rem(j,2),(8-j)*sqrt(3)/2];
    end
    r(7+(n-1)*30+5,:)=[3*(n-1)-1+b/2,6*sqrt(3)/2+b*sqrt(3)/2];
    for j=6:15
        r(7+(n-1)*30+j,:)=[3*(n-1)-1+0.5*rem(j,2),(12-j)*sqrt(3)/2];
    end
    for j=16:25
        r(7+(n-1)*30+j,:)=[3*(n-1)+0.5+0.5*rem(j,2),(19-j)*sqrt(3)/2];
    end
    r(7+(n-1)*30+26,:)=[3*(n-1)+1-b/2,-6*sqrt(3)/2-b*sqrt(3)/2];
    for j=27:29
        r(7+(n-1)*30+j,:)=[3*(n-1)+2.5-0.5*rem(j,2),(23-j)*sqrt(3)/2];
    end
    r(7+(n-1)*30+30,:)=[3*(n-1)+2+b/2,-6*sqrt(3)/2-b*sqrt(3)/2];
end

%plot DOS
[~,index]=sort(abs(E));
state=index(10);
figure;
armchairhexagon(centers);
A=sum(abs(eignV(:,state).^2));
hold on
%part1
for m=1:11
    i=set2(m,1);
    j=set2(m,2);
    plot([r(i,1),r(j,1)],[r(i,2),r(j,2)],'-k');
end
%part2
for n=2:N-1
    for m=1:4
        i=37+(n-2)*30+set4(m,1);
        j=37+(n-2)*30+set4(m,2);
        plot([r(i,1),r(j,1)],[r(i,2),r(j,2)],'-k');
    end
end
%part3
for m=1:11
    i=37+(N-2)*30+set6(m,1);
    j=37+(N-2)*30+set6(m,2);
    plot([r(i,1),r(j,1)],[r(i,2),r(j,2)],'-k');
end
for i=1:37*2+(N-2)*30
    if eignV(i,state)~=0
        plot(r(i,1),r(i,2),'or','MarkerSize',abs(eignV(i,state)).^2/A*200,'MarkerFace','r'); %plot circles with total size=200
    end
end
hold off
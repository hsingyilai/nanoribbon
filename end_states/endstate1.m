%try to verify the end state in Chen's paper on acsnano 2013
%parameter
V=-3; %nearest neighor interaction
N=30; %number of cells

%construct Hamitonian
H=zeros(26*N);
set1=[1;5;7;9;11;15;17;19;21;25];
set2=[1,4;3,6;5,28;7,14;9,16;11,18;13,20;15,34;17,36;19,38;21,24;23,26;25,48];
set3=zeros(12,1);
for i=1:12
    set3(i)=2*i+1;
end
set4=[1,2;3,-12;5,6;7,8;9,10;11,12;13,-2;15,16;17,18;19,20;21,22;25,26];
set5=[1,4;3,6;7,14;9,16;11,18;13,20;21,24;23,26];

%part 1
for k=1:10
    i=set1(k);
    H(i,i+1)=V;
    H(i+1,i)=V;
end
for k=1:13
    i=set2(k,1);
    j=set2(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:12
    i=set3(k);
    H(i,i-1)=V;
    H(i-1,i)=V;
end
%part 2
for n=2:N-1
    for k=1:12
        i=26*(n-1)+set4(k,1);
        j=26*(n-1)+set4(k,2);
        H(i,j)=V;
        H(j,i)=V;
    end
    for k=1:13
        i=26*(n-1)+set2(k,1);
        j=26*(n-1)+set2(k,2);
        H(i,j)=V;
        H(j,i)=V;
    end
    for k=1:12
        i=26*(n-1)+set3(k);
        H(i,i-1)=V;
        H(i-1,i)=V;
    end
end
%part 3
for k=1:12
    i=26*(N-1)+set4(k,1);
    j=26*(N-1)+set4(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:8
    i=26*(N-1)+set5(k,1);
    j=26*(N-1)+set5(k,2);
    H(i,j)=V;
    H(j,i)=V;
end
for k=1:12
    i=26*(N-1)+set3(k);
    H(i,i-1)=V;
    H(i-1,i)=V;
end
[eignV,D]=eig(H);

E=zeros(26*N,1);
for i=1:26*N
    E(i)=D(i,i);
end

% plot energy levels
figure('Position', [1400 500 220 320]);
hold on
for i=1:26*N
    plot([0,1],[E(i),E(i)],'r-');
end
hold off
box on
axis([-inf,inf,-inf,inf]);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('endstate1','FontSize',24);
ylabel('E (eV)','FontSize',22');
xticklabels({});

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
r=zeros(26*N,2);
for i=1:N
    for j=1:3
        r(26*(i-1)+j,:)=[-2.5+rem(j,2)*0.5+3*(i-1),(7-j)*sqrt(3)/2];
    end
    for j=4:13
        r(26*(i-1)+j,:)=[-1+rem(j,2)*0.5+3*(i-1),(10-j)*sqrt(3)/2];
    end
    for j=14:23 
        r(26*(i-1)+j,:)=[0.5+rem(j,2)*0.5+3*(i-1),(17-j)*sqrt(3)/2];
    end
    for j=24:26
        r(26*(i-1)+j,:)=[2+rem(j,2)*0.5+3*(i-1),(20-j)*sqrt(3)/2];
    end
end
figure;
A=sum(abs(eignV(:,13*N)).^2);
armchairhexagon(centers);
hold on
for i=1:26*N
plot(r(i,1),r(i,2),'or','MarkerSize',abs(eignV(i,13*N)).^2/A*200,'MarkerFace','r'); %plot circles with total size=200
end
hold off

%draw lines to seperate cells
line1=[-1,7*sqrt(3)/2;1.5,sqrt(3);1.5,-sqrt(3);4,-7*sqrt(3)/2];
line2=line1+[3,0;3,0;3,0;3,0];
line3=line2+[3,0;3,0;3,0;3,0];

hold on
plot(line1(:,1),line1(:,2),':b','LineWidth',1.5);
plot(line2(:,1),line2(:,2),':b','LineWidth',1.5);
plot(line3(:,1),line3(:,2),':b','LineWidth',1.5);
hold off

%highlight the unit cell
cell=[4.5,5*sqrt(3)/2;6,sqrt(3);6,0;6,-sqrt(3);7.5,-5*sqrt(3)/2];
armchairblue(cell);

hold on
plot([5,5.5],[4*sqrt(3)/2,3*sqrt(3)/2],'-b','LineWidth',2.5);
plot([7,6.5],[-4*sqrt(3)/2,-3*sqrt(3)/2],'-b','LineWidth',2.5);
hold off
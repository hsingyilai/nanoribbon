function [orbitals] = OwithH(N)
%out put the matrix containing the imformations of orbitals for ribbon in
%ACS 2013, key in the imformation of orbitals
orbitals=zeros(89+(N-2)*82+89,3); % x, y, orbital type
%part1
for i=1:3
    for j=1:3
        orbitals(26*(i-1)+j,:)=[-2.5+0.5*rem(j,2),(7-j)*sqrt(3)/2,i];
    end
    for j=4:13
        orbitals(26*(i-1)+j,:)=[-1+0.5*rem(j,2),(10-j)*sqrt(3)/2,i];
    end
    for j=14:23
        orbitals(26*(i-1)+j,:)=[0.5+0.5*rem(j,2),(17-j)*sqrt(3)/2,i];
    end
    for j=24:26
        orbitals(26*(i-1)+j,:)=[2+0.5*rem(j,2),(20-j)*sqrt(3)/2,i];
    end
end
orbitals(79,:)=[-1+0.83/2,3*sqrt(3)+0.83*sqrt(3)/2,4];
orbitals(80,:)=[-2-0.83/2,3*sqrt(3)+0.83*sqrt(3)/2,4];
orbitals(81,:)=[-2.5-0.83,5*sqrt(3)/2,4];
orbitals(82,:)=[-2-0.83/2,4*sqrt(3)/2-0.83*sqrt(3)/2,4];
for i=83:85
    orbitals(i,:)=[-1-0.83,sqrt(3)*(84-i),4];
end
orbitals(86,:)=[-0.5-0.83/2,-3*sqrt(3)/2-0.83*sqrt(3)/2,4];
orbitals(87,:)=[0.5-0.83,-5*sqrt(3)/2,4];
orbitals(88,:)=[1-0.83/2,-3*sqrt(3)-0.83*sqrt(3)/2,4];
orbitals(89,:)=[2+0.83/2,-3*sqrt(3)-0.83*sqrt(3)/2,4];
%part2
for n=2:N-1
    for i=1:78
        orbitals(89+82*(n-2)+i,:)=[orbitals(i,1)+3*(n-1),orbitals(i,2:3)];
    end
    orbitals(89+82*(n-2)+79,:)=[orbitals(79,1)+3*(n-1),orbitals(79,2:3)];
    orbitals(89+82*(n-2)+80,:)=[orbitals(80,1)+3*(n-1),orbitals(80,2:3)];
    orbitals(89+82*(n-2)+81,:)=[orbitals(88,1)+3*(n-1),orbitals(88,2:3)];
    orbitals(89+82*(n-2)+82,:)=[orbitals(89,1)+3*(n-1),orbitals(89,2:3)];
end
%part3
for i=1:78
    orbitals(89+82*(N-2)+i,:)=[orbitals(i,1)+3*(N-1),orbitals(i,2:3)];
end
orbitals(89+82*(N-2)+79,:)=[orbitals(88,1)+3*(N-1),orbitals(88,2:3)];
orbitals(89+82*(N-2)+80,:)=[orbitals(89,1)+3*(N-1),orbitals(89,2:3)];
orbitals(89+82*(N-2)+81,:)=[orbitals(77,1)+0.83+3*(N-1),orbitals(77,2),4];
orbitals(89+82*(N-2)+82,:)=[orbitals(76,1)+0.83/2+3*(N-1),orbitals(76,2)+0.83*sqrt(3)/2,4];
for i=83:85
    orbitals(89+82*(N-2)+i,:)=[orbitals(73-(i-82)*2,1)+0.83+3*(N-1),orbitals(73-(i-82)*2,2),4];
end
orbitals(89+82*(N-2)+86,:)=[orbitals(66,1)+3*(N-1)+0.83/2,orbitals(66,2)+0.83*sqrt(3)/2,4];
orbitals(89+82*(N-2)+87,:)=[orbitals(57,1)+3*(N-1)+0.83,orbitals(57,2),4];
orbitals(89+82*(N-2)+88,:)=[orbitals(56,1)+3*(N-1)+0.83/2,orbitals(56,2)+0.83*sqrt(3)/2,4];
orbitals(89+82*(N-2)+89,:)=[orbitals(1,1)+3*(N-1)-0.83/2,orbitals(1,2)+0.83*sqrt(3)/2,4];
end


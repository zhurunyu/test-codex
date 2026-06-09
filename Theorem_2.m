clc;
clear all;

N=4;         % 节点个数
n=1;         % 维数
eta_1=0.001;
eta_2=0.0025;
lambda=0.3; %触发系数

Jmax=500;%样本轨道数


global A_tilde B_tilde D L c

A_tilde=[0 0 0 1
         1 0 0 0
         0 1 0 0
         0 0 1 0];%跟随者邻接矩阵
B_tilde=diag([1 0 0 0]);  % 牵引矩阵
c=5;%耦合强度

%求拉普拉斯矩阵
d=zeros(N,1);
for i=1:N
    d(i)=sum(A_tilde(i,:));
end
D=diag(d);
L=D-A_tilde;      %拉普拉斯矩阵
H = L + B_tilde;

delta_time=0.01;
total_time_s = 12;% 仿真的时间长度

a=2.04;
tau_1 = 0.2;
tau_2 = 0.1;
T = tau_1 + tau_2;

s=0.5;

ei=cell(N,1);
x=cell(N,1);   
for i=1:N      
    x{i}(:,1)=i; 
    ei{i}(:,1) = x{i}(:,1)-s;
    
end


m=1;

p = ones(N,1);
t_triggered = cell(N,1);      
for i=1:N
    t_triggered{i}(p(i)) = 1;
    ei_trigger{i}(:,t_triggered{i}(p(i)))=ei{i}(:,t_triggered{i}(p(i)));
end


for h=1:1:40
   
    for k=1:1:30
    
        %领导者节点更新
        Sums=0*s(:,m);
        for j=1:Jmax
            s(:,m+1) = s(:,m) + 0.1*sin(s(:,m))*delta_time + 0.1*cos(s(:,m))*sqrt(delta_time)*randn;
            Sums = Sums + s(:,m+1);
        end
        s(:,m+1) = Sums/Jmax;
        
%         for i=1:N
%             uu(i,m) = 0;
%             for j=1:N
%                 if A_tilde(i,j)~=0
%                     uu(i,m) =uu(i,m) + c*(x{j}(:,t_triggered{i}(p(i)))-x{i}(:,t_triggered{i}(p(i))));
%                 end
%             end
%             uu(i,m) =  uu(i,m) + c*B_tilde(i,i)*(s(:,t_triggered{i}(p(i)))-x{i}(:,t_triggered{i}(p(i))));
%         end
        
        
        if ((h-1)*T <= (h-1)*T + (k-1)*delta_time)&&((h-1)*T + (k-1)*delta_time< (h-1)*T + tau_1)
            
            for i=1:N
                uu(i,m) = 0;
                for j=1:N
                    if A_tilde(i,j)~=0
                        uu(i,m) =uu(i,m) + c*(x{j}(:,t_triggered{i}(p(i)))-x{i}(:,t_triggered{i}(p(i))));
                    end
                end
                uu(i,m) =  uu(i,m) + c*B_tilde(i,i)*(s(:,t_triggered{i}(p(i)))-x{i}(:,t_triggered{i}(p(i))));
            end
            for i=1:N
            %跟随者节点更新
            Sumx=0*x{i}(:,m);
            for j=1:Jmax
                x{i}(:,m+1) = x{i}(:,m) + ( 0.1*(sin(x{i}(:,m))) +  uu(i,m) )*delta_time + 0.1*cos(x{i}(:,m))*sqrt(delta_time)*randn;
                Sumx = Sumx+x{i}(:,m+1);
            end
            x{i}(:,m+1) = Sumx/Jmax;
            ei{i}(:,m+1) = x{i}(:,m+1) - s(:,m+1);
            end
            
            norm_e_triggered(m+1)=0;
            for i=1:N
                norm_e_triggered(m+1) = norm_e_triggered(m+1) + norm((ei_trigger{i}(:,t_triggered{i}(p(i))))'*(ei_trigger{i}(:,t_triggered{i}(p(i)))),1);
            end
            threshold(m+1)= (eta_1/2)*norm_e_triggered(m+1) + eta_2*exp(-lambda*(m*delta_time));
            
            norm_delta(m+1)=0;
            for i=1:N
                norm_delta(m+1) = norm_delta(m+1) +norm(( uu(i,m))'*( uu(i,m)),1) +0.04*norm_e_triggered(m+1);
            end
            
            for i=1:N
                if norm_delta(m+1)/a*(exp(a*((m- t_triggered{i}(p(i)))*delta_time ))-1)>=threshold(m+1)
                    p(i)=p(i)+1;
                    t_triggered{i}(p(i))=m+1;
                    ei_trigger{i}(:,t_triggered{i}(p(i)))=ei{i}(:,m+1);
                end
            end
            
            
        elseif ((h-1)*T + tau_1  <= (h-1)*T + (k-1)*delta_time) && ( (h-1)*T + (k-1)*delta_time < h*T )
            for i=1:N
                uu(i,m) = 0;
            end
            for i=1:N
                Sumx=0*x{i}(:,m);
                for j=1:Jmax
                    x{i}(:,m+1) = x{i}(:,m) + 0.1*sin(x{i}(:,m))*delta_time + 0.1*cos(x{i}(:,m))*sqrt(delta_time)*randn;
                    Sumx = Sumx + x{i}(:,m+1);
                end
                x{i}(:,m+1) = Sumx/Jmax;
                ei{i}(:,m+1) = x{i}(:,m+1) - s(:,m+1);
            end
        end
        m=m+1;
    end  
end

time = 0.01:0.01:0.01*m;
size(time)
size(x{1})
m
t_triggered      


Co=jet(N); %画图颜色矩阵
figure;
for i=1:N
plot(time, ei{i},'Color',Co(i,:));
hold on;
end
axis([0 12 0 3.5])
xlabel('t/s');
ylabel('E[e_i(t)]');
legend('E[e_1(t)]', 'E[e_2(t)]', 'E[e_3(t)]', 'E[e_4(t)]');

figure
for i=1:N               
    plot((t_triggered{i})*delta_time,i,'.','Color',Co(i,:),'markersize',10);
    hold on;
end
set(gca,'ylim',[0,4.5],'ytick',(0:1:4.5));
xlabel('t/s');
ylabel('Agent');

figure
for i=1:N              
    plot([0:delta_time:(m-2)*delta_time],uu(i,:),'Color',Co(i,:),'LineWidth',1.5);
    hold on
end
xlabel('t/s');ylabel('Control input: u_i(t)');
 axis([0 (m-1)*delta_time -15 15])
 legend('u_{1}','u_{2}','u_{3}','u_{4}');

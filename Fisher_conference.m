%% for huxley conference paper  2 demintional fisher term
fprintf('\n')
 Mh =11;
Axhstep=zeros(Mh,1);%MaxD=zeros(Mh,15);
h0=TIME/2; %IDO/100000000
 ULH=zeros(N,1);u1=zeros(N,1);crn=zeros(N,1);UDF=zeros(N,1);
uodd=zeros(N,1); UTEMP=zeros(N,1); U=zeros(N,1);  uimp=zeros(N,1);UTEMP2=zeros(N,1);a0=zeros(N,1); %%Final U and temporary results
rN=zeros(N,1);ee=zeros(N,1); Neb1=zeros(N,1);Neb2=zeros(N,1);Neb3=zeros(N,1);Neb4=zeros(N,1);
e1e=zeros(N,1); e1e2=zeros(N,1);ee2=zeros(N,1);ee13=zeros(N,1);ee23=zeros(N,1);

%% error section 
MaxD= zeros(Mh,1,'double');
AbsDU_ULH= zeros(N,1,'double'); Run_ULH=zeros(Mh,1,'double');Run_u1=zeros(Mh,1,'double');Run_U=zeros(Mh,1,'double');
AbsDU_DF= zeros(N,1,'double'); Run_UDF=zeros(Mh,1,'double');Run_crn2=zeros(Mh,1,'double');
AbsDU_uodd= zeros(N,1,'double'); Run_uodd=zeros(Mh,1,'double'); 
AbsDU_uimp= zeros(N,1,'double'); Run_uimp=zeros(Mh,1,'double'); 
DifQ=zeros(Mh,1,'double');AveD=zeros(Mh,1,'double');ARE=zeros(Mh,1,'double');
Sum_Log_MaxD=zeros(Mh,1,'double'); Sum_Log_AveD=zeros(Mh,1,'double');Sum_Log_DifQ=zeros(Mh,1,'double');  
AbsDU_crn= zeros(N,1,'double');AbsDU_crn2= zeros(N,1,'double');Run_crn=zeros(Mh,1,'double');   
tic
for ih=1:Mh
    h=h0/(2^ih); T = ceil(TIME/h+0.99); 
    Axhstep(ih)=h;
taxis=zeros(T,1); t0=0;tf=t0+TIME;  %%physical time
for t=1:T
      taxis(t)=t0+(t-1)*h;
end
for i=1:N  
    rN(i)=-h*M1(i,i);
 end
for i=1:N
rx=rem(i,Nx);
    if (rx>1 || rx<1) Neb1(i)=h*M1(i,i-1); end  %bal szomszéd
    if (rx>0) Neb2(i)= h*M1(i,i+1); end %jobb szomszéd
    if (i>Nx) Neb3(i)=h*M1(i,i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) Neb4(i)=h*M1(i,i+Nx); end %alsó szomszéd
end
for i=1:N  
   ee(i)=exp(-rN(i)); ee2(i)=exp(-rN(i)/2);ee13(i)=exp(-rN(i)/3);ee23(i)=exp(-rN(i)*2/3);
   if(rN(i)>0.01)  
      e1e(i)=1-ee(i); e1e2(i)=1-ee2(i);
  else
    e1e(i)=0; e1e2(i)=0;
    for s=1:10
      e1e(i)=e1e(i)-(-rN(i))^s/factorial(s); e1e2(i)=e1e2(i)-(-rN(i)/2)^s/factorial(s);
    end 
   end
end
ES=exp(-bet*h/2);EShalf=exp(-bet*h/4); Eta=exp(-bet*h);

%% euler method, FTCS
for iRun=1:1:NRun 
tStart = tic; u1=U0;
for t=1:T-1 %%tind is the index of the time, always integer
for i=1:N %%% E.Euler
rx=rem(i,Nx);a0(i)=k(i);
      if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*u1(i-1); end  %bal szomszéd
    if (rx>0) a0(i)=a0(i)+ Neb2(i)*u1(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*u1(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*u1(i+Nx); end %alsó szomszéd      
UTEMP(i)=a0(i)+u1(i)*(1-rN(i))+h*bet*u1(i)*(1-u1(i)); 
end
u1=UTEMP;
end
 tStop = toc( tStart );  Run_u1(ih) = Run_u1(ih)+tStop/double( NRun ); 
end % i run 
AbsDU_u1= abs(URef-u1); MaxD(ih,1)= max( AbsDU_u1);%AveD(ih,7)= mean( AbsDU_ULH);DifQ(ih,7)=sum( C.*AbsDU_ULH);

%% LH quasi exact
for iRun=1:1:NRun 
    tStart = tic; ULH(:)=U0(:);%% Initialization
 ULH=ULH./(ULH+(1-ULH).*EShalf);
for i=2:2:N  %%% odd
      rx=rem(i,Nx);a0(i)=k(i);
if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*ULH(i-1); end  %bal szomszéd
if (rx>0) a0(i)=a0(i)+ Neb2(i)*ULH(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*ULH(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*ULH(i+Nx); end %alsó szomszéd      
  ULH(i)=(ULH(i)+ a0(i)/2)/(1+rN(i)/2); % Theta 0 
end
 ULH=ULH./(ULH+(1-ULH).*EShalf); 
%% BIG LOOP FOR TIME FOR THE LEAPFROG
 for t=1:1:T-1
   for i=1:2:N  %%%  even
       rx=rem(i,Nx); a0(i)=k(i);
      if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*ULH(i-1); end  %bal szomszéd
    if (rx>0) a0(i)=a0(i)+ Neb2(i)*ULH(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*ULH(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*ULH(i+Nx); end   
    ULH(i)=((1-rN(i)/2)*ULH(i)+ a0(i))/(1+rN(i)/2); % Theta 1/2
   end
 if (taxis(t+1)<tf-0.8*h)
  ULH=ULH./(ULH+(1-ULH)*ES);
  for i=2:2:N %%% odd
   rx=rem(i,Nx); a0(i)=k(i);
    if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*ULH(i-1); end  %bal szomszéd
    if (rx>0) a0(i)=a0(i)+ Neb2(i)*ULH(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*ULH(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*ULH(i+Nx); end  
 ULH(i)=((1-rN(i)/2)*ULH(i)+ a0(i))/(1+rN(i)/2); % Theta 1/2
  end 
 ULH=ULH./(ULH+(1-ULH).*ES);
  else
  ULH=ULH./(ULH+(1-ULH).*EShalf);
  for i=2:2:N  %% even
       rx=rem(i,Nx); a0(i)=k(i);
    if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*ULH(i-1); end  %bal szomszéd
    if (rx>0) a0(i)=a0(i)+ Neb2(i)*ULH(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*ULH(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*ULH(i+Nx); end %alsó szomszéd
           ULH(i)=((1-rN(i)/4)*ULH(i)+ a0(i)/2)/(1+rN(i)/4); % Theta 1/2
   end  
  ULH=ULH./(ULH+(1-ULH).*EShalf);      
 end 
 end 
 tStop = toc( tStart );Run_ULH(ih) = Run_ULH(ih)+tStop/double( NRun ); 
end % i run 
AbsDU_ULH= abs(URef-ULH); MaxD(ih,2)= max( AbsDU_ULH);%AveD(ih,7)= mean( AbsDU_ULH);DifQ(ih,7)=sum( C.*AbsDU_ULH);
%% Dufort-Frankel,PI
for iRun=1:1:NRun 
  tStart = tic; UDF(:)=U0(:); Uold(:)=UDF(:);
for i=1:N      
    rx=rem(i,Nx);a0(i)=k(i);
    if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*UDF(i-1); end  %bal szomszéd
    if (rx>0) a0(i)=a0(i)+ Neb2(i)*UDF(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*UDF(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*UDF(i+Nx); end %alsó szomszéd     
       ht=bet*h*UDF(i);
    UTEMP(i)=(UDF(i)+ht+a0(i))/(1+rN(i)+ht);
 %%UTEMP(i)=(UDF(i)+ a0(i) + h*bet*UDF(i)*(1-UDF(i)))/(1+rN(i));    
% UTEMP(i)=((1+bet*h*(1-UDF(i)/2))*UDF(i)+ a0(i))/(1+rN(i)+h*0.5*bet*UDF(i)); 
end
  UDF=UTEMP;
  for t=2:T-1
  for i=1:N
        rx=rem(i,Nx);a0(i)=k(i);
    if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*UDF(i-1); end  %bal szomszéd
    if (rx>0) a0(i)=a0(i)+ Neb2(i)*UDF(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*UDF(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*UDF(i+Nx); end %alsó szomszéd        
ht=2*bet*h*UDF(i);
    UTEMP(i)=((1-rN(i))*Uold(i)+2*a0(i)+ht)/(1+rN(i)+ht);
% UTEMP(i)=((1-rN(i))*Uold(i)+2*a0(i)+2*h*bet*UDF(i)*(1-UDF(i)))/(1+rN(i));%%mix
%  UTEMP(i)=((1-rN(i))*Uold(i)+2*bet*h*(1-UDF(i)/2)*UDF(i)+ 2*a0(i))/(1+rN(i)+h*bet*UDF(i));
  end
 Uold=UDF; UDF=UTEMP; 
  end 
   tStop = toc( tStart ); Run_UDF(ih)= Run_UDF(ih)+tStop/double( NRun ); 
end % i run
AbsDU_UDF= abs(URef-UDF);MaxD(ih,3) = max(AbsDU_UDF); %AveD(ih,6)= mean( AbsDU_UDF);DifQ(ih,6)= sum( C.* AbsDU_UDF); %% Dufort-Frankel,pi
%% OOEH quasi exact
for iRun=1:1:NRun tStart = tic; uodd(:)=U0(:);
 for i=1:1:N
    cpar(i)=(-1)^i;
end
tic 
for t=1:T-1
  uodd=uodd./(uodd+(1-uodd)*ES);
    for i=1:N  %%% E.Euler
        if (cpar(i)<0) 
     rx=rem(i,Nx);  a0(i)=k(i);
    if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*uodd(i-1); end  %bal szomszéd
    if (rx>0) a0(i)=a0(i)+ Neb2(i)*uodd(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*uodd(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*uodd(i+Nx); end %alsó szomszéd    
  uodd(i)=a0(i)+(1-rN(i))*uodd(i);
 end 
end
for i=1:N  %%% UPFD
        if (cpar(i)>0)
     rx=rem(i,Nx);  a0(i)=k(i);
    if (rx>1 || rx<1) a0(i)=a0(i)+Neb1(i)*uodd(i-1); end  %bal szomszéd
    if (rx>0) a0(i)=a0(i)+ Neb2(i)*uodd(i+1); end %jobb szomszéd
    if (i>Nx) a0(i)=a0(i)+ Neb3(i)*uodd(i-Nx); end  %felsõ szomszéd
    if (i<=Nx*(Nz-1)) a0(i)=a0(i)+Neb4(i)*uodd(i+Nx); end %alsó szomszéd    
        uodd(i)=(uodd(i)+a0(i))/(1+rN(i));
        end 
end
cpar=-cpar;
%uodd=uodd*(1+bet*h)./(1+bet*h*uodd);
uodd=uodd./(uodd+(1-uodd)*ES);
 end % i run 
 tStop = toc( tStart );Run_uodd(ih) = Run_uodd(ih)+tStop/double( NRun ); % Evaluate Running Time.
end 
AbsDU_uodd=abs(URef-uodd);MaxD(ih,4)= max( AbsDU_uodd);%AveD(ih,8)= mean(AbsDU_uodd);DifQ(ih,8)=sum(C.*AbsDU_uodd);

%% implicit PI
for iRun=1:1:NRun 
 tStart = tic;
 uimp=U0; 
for t =1:T-1
    % Half-step reaction
    uimp = uimp ./ (uimp + (1 - uimp).*ES);  % Approximate half-step (?)
  S = (eye(N)-h*M) \ uimp; % Implicit diffusion step
   S = S ./ (S + (1 - S).*ES);
uimp=S;
end
tStop = toc( tStart ); Run_uimp(ih) = Run_uimp(ih)+tStop/double( NRun ); % Evaluate Running Time.
end 
AbsDU_uimp=abs(URef-uimp);MaxD(ih,5)= max( AbsDU_uimp);
%% implicit newton rapsom method
max_iter = 50;
tol = 1e-10;
dt = h; 
for iRun=1:1:NRun 
    tStart = tic;
UI = U0;   % Start from initial condition

for t =1:T-1
    
Uold = UI;
Unew = Uold;% Initial guess

for iter = 1:max_iter
    % Nonlinear term
    fU = bet * (Unew .* (1 - Unew));
    dfU = bet * (1 -2*Unew );

    % Residual: F(U) = U - dt*(M1*U + fU + k) - Un
    F = Unew - dt * (M * Unew + fU) - Uold;

    % Jacobian: J = I - dt*(M1 + diag(dfU))
    J = eye(N) - dt * (M + diag(dfU));

    % Solve for Newton step
    deltaU = -J \ F;
    Unew = Unew + deltaU;

    % Check convergence
    if norm(deltaU, inf) < tol
        %fprintf('Newton converged in %d iterations\n', iter);
        break;
    end

    if iter == max_iter
       % warning('Newton did not converge.');
    end
    UI=Unew;
end
end
% Store result
URef_newton = Unew;
  
tStop = toc( tStart );Run_U(ih) = Run_U(ih)+tStop/double( NRun ); % Evaluate Running Time.
end
MaxD(ih,6)=norm(URef-Unew); %%vU(4,:) = URef_newton;

%% crank _nikolson method pi method
for iRun=1:1:NRun 
  tStart = tic; 
  crn(:)=U0(:);
A=(eye(N)-h/2*M);B=(eye(N)+h/2*M); Y=A\B; 
for t=1:T-1
crn=crn./(crn+(1-crn).*ES);
crn=Y*crn;
crn=crn./(crn+(1-crn).*ES);
end
tStop = toc( tStart ); Run_crn(ih)= Run_crn(ih)+tStop/double( NRun ); 
end 
AbsDU_crn  = abs(URef-crn);MaxD(ih,7) = max(AbsDU_crn); 

%% CR method newton rapson
max_iter = 50;
tol = h*1e-7;
dt = h; 
for iRun=1:1:NRun 
    tStart = tic;
Ucrn = U0;   % Start from initial condition

for t =1:T-1
    
Uold = Ucrn;
Unew = Uold;% Initial guess

% Evaluate nonlinear part at previous time step (U^n)
Fold =  bet * (Uold.* (1 - Uold));
RHS = Uold + 0.5 * dt * (M * Uold + Fold);

for iter = 1:max_iter
    % Evaluate nonlinear part at current guess
    fnew = bet * (Unew .* (1 - Unew));
    dfU = bet * (1 -2 * Unew );  % d/dU of fU

    % Residual G(U)
    F = Unew - 0.5 * dt * ( M * Unew+ fnew) - RHS;

    % Jacobian: J = I - 0.5 * dt * (M1 + diag(dfU))
    J = eye(N) - 0.5 * dt * (M + diag(dfU));

    % Solve for Newton update
    deltaU = -J \ F;
    Unew = Unew + deltaU;

    if norm(deltaU, inf) < tol
       % fprintf('Crank-Nicolson Newton converged in %d iterations\n', iter);
        break;
    end

    if iter == max_iter
      %  warning('Newton did not converge for Crank-Nicolson');
    end
end

% Store result
Ucrn = Unew;
end

tStop = toc( tStart );Run_crn2(ih) = Run_crn2(ih)+tStop/double( NRun ); % Evaluate Running Time.
end
MaxD(ih,8)=norm(URef-Ucrn);
end
%%
% for ie=1:3    
% Sum_Log_MaxD(ie)=double(sum(log10(MaxD(:,ie))));
% Sum_Log_AveD(ie)=double( sum(log10(AveD(:,ie))));
% Sum_Log_DifQ(ie)=double(sum(log10(DifQ(:,ie))));
% ARE(ie)=double((Sum_Log_MaxD(ie)+Sum_Log_AveD(ie)+Sum_Log_DifQ(ie))/(3.0 )); 
% end
NO=zeros(Mh-1,15); %% Numerical order
black = [0 0 0];
yellow         = [0.95 0.9 0.05];  chocolate_yellow = [0.5 0.4 0.45];
yellowgreen         = [0.65 0.95 0];  candy_pink= [0.5 0.89 0.075];  candy= [0.56 0.39 0.05];
green = [0, 0.9, 0.4];    candy_pink_chocolate= [0.65 0.679 0.0785]; candy_pink_light_blue= [0.75 0.89 0.095];
light_greenblue     = [0, 0.9, 1]; chocolate_light_greenblue     = [0.9, 0.29, 1];
orange	= [1, 0.3, 0.3]; chocolate_orange= [0.81, 0.63, 0.3];
greenblue	 =    [0.5,	0.8,	0.7];
lightblue		= [0.5,	0.8,	1]; lightblue_chocolate= [0.45,	0.18,0.21];
darkblue =	[0.1,	0.1,0.7]; darkblue_chocolate=	[0.9,	0.51,0.37];
purple = [0.7 , 0, 0.8];  purple_green = [0.47 , 0.3, 0.28];
darkyellow =	[0.9, 0.6, 0.2];  chocolate_darkyellow =	[0.19, 0.26, 0.24];
magenta     = [1, 0.4, 1]; darkredmagenta     = [1, 0.4, 1];
darkred = [0.6, 0.1, 0.1];brown_darkred = [0.8, 0.8, 0.1];
RedMagenta	 =    [1, 0.1, 0.7];brown = [0.16, 0.15, 0.17];
dark_purple   = [0.55, 0.1, 0.4]; pink_darkred = [0.26, 0.21, 0.21];
chocolate = [0.008, 0.9, 0.5]; green_chocolate = [0.01, 0.4, 0.5];
violent = [0.8, 0.9, 0.5];pale_grey = [0.18, 0.69, 0.5]; 
pale_grey_chocolate = [0.68, 0.29, 0.5];
waterleaf = [0.3, 0.099, 0.05]; chocolate_waterleaf = [0.23, 0.199, 0.45];
jaguar_waterleaf = [0.43, 0.699, 0.05];

 figure('Name', 'Errors as a fuction of time step h wit quasi ecaxt ');   

	plot(Axhstep(:),MaxD(:,1), "--o", 'Color',black, 'LineWidth', 2.5, 'MarkerSize',6); %% cn 
   	hold on;
    plot(Axhstep(:),MaxD(:,2), ':v',  'Color', darkyellow, 'LineWidth', 3, 'MarkerSize',8); %% cncn p=1/3
	hold on;
    plot(Axhstep(:),MaxD(:,3), '-*',  'Color', yellowgreen, 'LineWidth', 1.5, 'MarkerSize',10); %% 
    hold on;
	plot(Axhstep(:),MaxD(:,4), '-p',  'Color', green, 'LineWidth', 1.4, 'MarkerSize',5); %% cncn p=1/3
	hold on;
    plot(Axhstep(:),MaxD(:,5), ':',  'Color', magenta, 'LineWidth', 3, 'MarkerSize',14); %% cncn p=1/3
	hold on;
     plot(Axhstep(:),MaxD(:,6), ':x',  'Color', purple, 'LineWidth', 1.5, 'MarkerSize',16); %% cncn p=1/3
   	hold on;
     plot(Axhstep(:),MaxD(:,7), '-d',  'Color', lightblue, 'LineWidth', 1.8,'MarkerSize',10); %% cncn p=3/4
   	hold on;
    plot(Axhstep(:),MaxD(:,8), '-.h',  'Color',yellow, 'LineWidth', 4,'MarkerSize',6.5); %% Heun Ave
	hold on;
    hold off;
    Legend=legend({'FTCS','LH','DF','OOEH','implicit','Implicit-Newton-rapson','CRn','CRn-newton-rapson'},'Location','southeast', 'FontSize', 14);
set(Legend, 'FontSize', 14); 
set(Legend, 'FontWeight', 'bold');
XLabel = xlabel('Time step size');
set(XLabel, 'FontSize', 14);
set(XLabel, 'FontWeight', 'bold');
YLabel = ylabel('Error');
set(YLabel, 'FontSize', 14); 
set(YLabel, 'FontWeight', 'bold');
Ax = gca;
Ax.XAxis.FontSize = 14;
Ax.YAxis.FontSize = 14;
Ax.FontWeight = 'bold';
Ax.LineWidth = 1.2;
set(gca,'xScale','log')
set(gca,'yScale','log')
grid on

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 figure  ('Name', 'Errors as a fuction of Runningquasi Time');  
plot(Run_u1(:),MaxD(:,1), "--o", 'Color',black, 'LineWidth', 2.5, 'MarkerSize',6); %% cn 
   	hold on;
    plot(Run_ULH(:),MaxD(:,2), ':v',  'Color', darkyellow, 'LineWidth', 3, 'MarkerSize',8); %% cncn p=1/3
	hold on;
    plot(Run_UDF(:),MaxD(:,3), '-*',  'Color', yellowgreen, 'LineWidth', 1.5, 'MarkerSize',10); %% 
    hold on;
	plot(Run_uodd(:),MaxD(:,4), '-p',  'Color', green, 'LineWidth', 1.4, 'MarkerSize',5); %% cncn p=1/3
	hold on;
    plot(Run_uimp(:),MaxD(:,5), ':',  'Color', magenta, 'LineWidth', 3, 'MarkerSize',14); %% cncn p=1/3
	hold on;
     plot(Run_U(:),MaxD(:,6), ':x',  'Color', purple, 'LineWidth', 1.5, 'MarkerSize',16); %% cncn p=1/3
   	hold on;
     plot(Run_crn(:),MaxD(:,7), '-d',  'Color', lightblue, 'LineWidth', 1.8,'MarkerSize',10); %% cncn p=3/4
   	hold on;
    plot(Run_crn2(:),MaxD(:,8), '-.h',  'Color',yellow, 'LineWidth', 4,'MarkerSize',6.5); %% Heun Ave
	hold on;
hold off;
    Legend=legend({'FTCS','LH','DF','OOEH','implicit','Implicit-Newton-rapson','CRn','CRn-newton-rapson','CLQ','CLQQ','CLQ3','CLQ4','LH','LH-CNe','RK4','DFin','DFPIdouble','OEH',"Imp-Newton","CN-Newton","Imp-Newton_fisher","CN-Newton_fisher"},'Location','southeast', 'FontSize', 14);
set(Legend, 'FontSize', 14);  
set(Legend, 'FontWeight', 'bold');
XLabel = xlabel('Running time');
set(XLabel, 'FontSize', 14);
set(XLabel, 'FontWeight', 'bold');
YLabel = ylabel('Error');
set(YLabel, 'FontSize', 14); 
set(YLabel, 'FontWeight', 'bold');
Ax = gca;
Ax.XAxis.FontSize = 14;
Ax.YAxis.FontSize = 14;
Ax.FontWeight = 'bold';
Ax.LineWidth = 1.2;
set(gca,'xScale','log')
set(gca,'yScale','log')
grid on

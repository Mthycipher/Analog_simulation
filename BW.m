function [B]= BW(fs,M,signaltype)
therehold=0.01*max(abs(M));
index=find(fs>=0 & abs(M)>=therehold);
f_low  = min(fs(index));
f_high = max(fs(index));   
switch lower(signaltype)
        case 'bb'
            B = f_high;

       case 'bp'
            B = f_high - f_low;
end
end

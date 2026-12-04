clear;
close all;
seed_value = [ 0 0 1 1 0 1 1 1 0];
pilot_length = 768; %%because currently im  doing for the pilot symbols of length 128
pilot_bits = zeros(pilot_length,1);   %%create a column with pilot length to collect the output bits
reg = seed_value;
for k = 1:pilot_length
    pilot_bits(k) = reg(9);
    feedback = xor(reg(5),reg(9));
    reg = [feedback,reg(1:8)];
end
b=pilot_bits;
num_symbols = numel(b)/ 6;
pilot_QAM_symbols = zeros(num_symbols,1);
for k = 0:num_symbols-1
    I = (1-2*b(6*k+1))*(4-(1-2*b(6*k+3))*(2-(1-2*b(6*k+5))));
    Q = (1-2*b(6*k+2))*(4-(1-2*b(6*k+4))*(2-(1-2*b(6*k+6))));
    pilot_QAM_symbols(k+1) = (I+1*1i*Q)/sqrt(42);
end
disp(size(pilot_QAM_symbols))  % Expected: 128   1
disp(pilot_QAM_symbols)
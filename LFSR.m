% Assignment: LFSR M-sequences
% This script generates an M-sequence using an LFSR and performs various tasks.
% Written step-by-step over several days.

% Part 1: Generate the M-sequence
m = 10; % Number of cells in the LFSR
N = 2^m - 1; % Period of the M-sequence (2^m - 1)
% Random seed - different from 1010101010
seed = [1 0 1 1 0 1 0 0 1 1];

% Create the PN sequence generator
pnSequence = comm.PNSequence('Polynomial', [10 3 0], ...
    'SamplesPerFrame', N, 'InitialConditions', seed);

% Generate the full M-sequence
v = pnSequence(); % Binary sequence
v_bipolar = 2 * v - 1; % Convert 0 -> -1 and 1 -> +1

% Plot the first 20 bits of the bipolar sequence
figure;
stairs(0:19, v_bipolar(1:20), 'LineWidth', 1.5); % Make a step plot
xlim([0 20]); % Focus on the first 20 bits
ylim([-1.5 1.5]); % Keep it clean
grid on;
title('First 20 Bits of Bipolar M-sequence');
xlabel('n');
ylabel('v''(n)');

% Count the number of 1s and 0s
N1 = sum(v); % Total number of 1s
N0 = N - N1; % Total number of 0s
disp(['Number of 1s: ', num2str(N1)]);
disp(['Number of 0s: ', num2str(N0)]);

% Check if N1 = N0 + 1
if N1 == N0 + 1
    disp('The property N1 = N0 + 1 is satisfied!');
else
    disp('Something is wrong, check the sequence!');
end

% Part 2: Run-length analysis
% Find where bits switch from 0 to 1 or 1 to 0
runs = diff([0; v; 0]); % Add zeros at the edges for transitions
run_lengths = diff(find(runs)); % Count the lengths of runs

% Count the number of runs of each length
max_run_length = max(run_lengths);
Ni = histcounts(run_lengths, 1:max_run_length+1); % Total runs of each length

% Separate runs of 0s and 1s
zero_runs = run_lengths(v(find(runs(2:end)) == 1)); % Runs of zeros
one_runs = run_lengths(v(find(runs(2:end)) == 0)); % Runs of ones
Ni_0 = histcounts(zero_runs, 1:max_run_length+1); % Runs of zeros
Ni_1 = histcounts(one_runs, 1:max_run_length+1); % Runs of ones

% Display run lengths in a table
disp('Run Length Analysis:');
disp('Run Length | Total Runs | Zero Runs | One Runs');
for i = 1:max_run_length
    fprintf('%10d | %11d | %10d | %9d\n', i, Ni(i), Ni_0(i), Ni_1(i));
end

% Part 3: Compute autocorrelation
% This calculates how similar the sequence is to itself at different shifts
autocorr = ifft(fft(v_bipolar) .* conj(fft(v_bipolar))); % Autocorrelation
autocorr = real(autocorr); % Get the real part
tau = -(N-1)/2:(N-1)/2; % Lag values (centered)

% Plot autocorrelation
figure;
plot(tau, fftshift(autocorr), 'LineWidth', 1.5); % Shift for better display
grid on;
title('Autocorrelation of M-sequence');
xlabel('Lag \tau');
ylabel('R(\tau)');

% Verify autocorrelation properties
disp(['R(0): ', num2str(autocorr(N))]); % Should be equal to N
disp(['R(\tau != 0): ', num2str(autocorr(1))]); % Should be -1 for other tau

% Part 4: Breaking the LFSR
% Intercepted portion of the key
intercepted_key = [1 1 1 1 0 0 0 0 1 1 1 0 1 1 1 1 1 0 1 0 ...
                   1 1 0 1 1 1 1 0 0 1 0 0 0 1 0 1 1 0]; % Provided key

% Try to find the LFSR size and feedback taps
for m = 3:15
    % Create a matrix A of past bits
    A = zeros(length(intercepted_key) - m, m);
    for i = 1:(length(intercepted_key) - m)
        A(i, :) = intercepted_key(i:i+m-1);
    end
    
    % Solve b = Ax in GF(2)
    b = intercepted_key(m+1:end)';
    [x, v] = gflineq(A, b, 2); % Solve in GF(2)
    
    % Check if solution is valid
    if v == 1
        disp(['Found solution for m = ', num2str(m)]);
        disp('Feedback taps:');
        disp(x');
        break;
    end
end

% Generate the next 20 bits of the intercepted key
if v == 1
    % Use the taps and seed to recreate the LFSR
    lfsr = comm.PNSequence('Polynomial', [find(x)' - 1, 0], ...
        'SamplesPerFrame', 60, 'InitialConditions', intercepted_key(1:m));
    full_sequence = lfsr(); % Generate full sequence
    next_20_bits = full_sequence(length(intercepted_key)+1:length(intercepted_key)+20);
    disp('Next 20 bits of the key:');
    disp(next_20_bits');
else
    disp('Could not find a solution. Try increasing m.');
end

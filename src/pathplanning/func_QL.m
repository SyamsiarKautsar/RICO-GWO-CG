function [path, directions, obstacles, tc] = func_QL(gsize, inb, outb, obst, numb)
    % Start timing
    %clear all;
    %tic;
   % Define the grid size
     %grid_size = [5, 9];
    %grid_size = [10, 10];
    grid_size = gsize; %[10, 10];
    grid_area = grid_size+2;
    %========5 9=============
    %inbound = [0, 2];
    %outbound = [6, 8];
    % inbound = [6, 2];
    % outbound = [2, 10];
    %=======10 10============
    % inbound = [2 11];
    % outbound = [9 0];
    % inbound = [2 0];
    % outbound = [11 9];
    %inbound = [9 0];
    %outbound = [2 11];
    inbound = inb;
    outbound = outb;
    
    obs =[obst];
    if inbound(1,1) == 0
        xm = 1; ym = 0;
        obs = [obs; inbound(1,1)+1 inbound(1,2)-1];
        obs = [obs; inbound(1,1)+1 inbound(1,2)+1];
    elseif inbound(1,2) == 0
        xm = 0; ym = 1;
        obs = [obs; inbound(1,1)-1 inbound(1,2)+1];
        obs = [obs; inbound(1,1)+1 inbound(1,2)+1];
    elseif inbound(1,1) > grid_size(1,1)
        xm = -1; ym = 0;
        obs = [obs; inbound(1,1)-1 inbound(1,2)-1];
        obs = [obs; inbound(1,1)-1 inbound(1,2)+1];
    elseif inbound(1,2) > grid_size(1,2)
        xm = 0; ym = -1;
        obs = [obs; inbound(1,1)+1 inbound(1,2)-1];
        obs = [obs; inbound(1,1)-1 inbound(1,2)-1];
    end
    if outbound(1,1) == 0
        xmo = 1; ymo = 0; %kiri
        obs = [obs; outbound(1,1)+1 outbound(1,2)-1];
        obs = [obs; outbound(1,1)+1 outbound(1,2)+1];
    elseif outbound(1,2) == 0
        xmo = 0; ymo = 1; %bawah
        obs = [obs; outbound(1,1)-1 outbound(1,2)+1];
        obs = [obs; outbound(1,1)+1 outbound(1,2)+1];
    elseif outbound(1,1) > grid_size(1,1)
        xmo = -1; ymo = 0; %kanan
        obs = [obs; outbound(1,1)-1 outbound(1,2)-1];
        obs = [obs; outbound(1,1)-1 outbound(1,2)+1];
    elseif outbound(1,2) > grid_size(1,2)
        xmo = 0; ymo = -1;  %atas
        obs = [obs; outbound(1,1)+1 outbound(1,2)-1];
        obs = [obs; outbound(1,1)-1 outbound(1,2)-1];
    end
    start_point = inbound + [xm ym];
    end_point = outbound + [xmo ymo];
    
    obstacles = obs;
 
    % obstacles = [
    %     1,5
    % ];;
    
    % Initialize the grid map
    grid_map = zeros(grid_size);
    %display(grid_map)
    
       % Mark obstacles in the grid map
   
    for i = 1:size(obstacles, 1)
        grid_map(obstacles(i, 1), obstacles(i, 2)) = 1;
    end
    
    % Parameters for Q-learning
    alpha = 0.8; % Learning rate
    gamma = 0.8; % Discount factor
    epsilon = 0.8; % Exploration rate
    num_episodes = 1000;
    
    % Initialize Q-table
    Q = zeros([grid_size, 8]);

    %total_rewards = zeros(1, num_episodes); % Array to store total rewards
    
    % Define possible actions (8-connected grid)
    actions = [
        -1,  0; % Up
         1,  0; % Down
         0, -1; % Left
         0,  1; % Right
        -1, -1; % Up-Left
        -1,  1; % Up-Right
         1, -1; % Down-Left
         1,  1; % Down-Right
    ];
    
    % Q-learning algorithm
    for episode = 1:num_episodes
        state = start_point;
        %episode_reward = 0; % 
        while ~isequal(state, end_point)
            if rand < epsilon
                % Exploration: choose a random action
                action_index = randi(8);
            else
                % Exploitation: choose the best action from Q-table
                [~, action_index] = max(Q(state(1), state(2), :));
            end
            
            action = actions(action_index, :);
            next_state = state + action;
            % Reward tracking
           

            % Check if the next state is valid
            if next_state(1) > 0 && next_state(1) <= grid_size(1) && ...
               next_state(2) > 0 && next_state(2) <= grid_size(2) && ...
               grid_map(next_state(1), next_state(2)) == 0
           
                % Reward function
                if isequal(next_state, end_point)
                    reward = 100;
                else
                    reward = -1;
                end
                %episode_reward = episode_reward + reward;

                % Update Q-value
                best_next_action_value = max(Q(next_state(1), next_state(2), :));
                Q(state(1), state(2), action_index) = Q(state(1), state(2), action_index) + ...
                    alpha * (reward + gamma * best_next_action_value - Q(state(1), state(2), action_index));
                
                % Move to the next state
                state = next_state;
            end
        end
        %total_rewards(episode) = episode_reward;
    end
    
    % Extract the path from Q-table
    path = [];
    state = start_point;
    directions = [];
    
    % Greedy extraction restricted to VALID moves (inside the grid and not
    % an obstacle). Invalid moves are never updated during training, so
    % their Q-value stays 0; on long paths (15 steps or more with gamma =
    % 0.8 and reward -1/+100) the Q-values of the valid moves become
    % negative and the unrestricted argmax picked an invalid move (index
    % error or endless loop). Wherever the best valid move has a positive
    % Q-value, this gives exactly the same path as the original code.
    maxSteps = numel(grid_map);
    while ~isequal(state, end_point)
        path = [path; state];
        qs = squeeze(Q(state(1), state(2), :))';
        for a = 1:8
            nxt = state + actions(a, :);
            if nxt(1) < 1 || nxt(1) > grid_size(1) || nxt(2) < 1 || nxt(2) > grid_size(2) || ...
               grid_map(nxt(1), nxt(2)) == 1
                qs(a) = -Inf;
            end
        end
        [~, action_index] = max(qs);
        action = actions(action_index, :);
        state = state + action;
        directions = [directions; action];
        if size(path,1) > maxSteps
            error('func_QL:noPath', ['Greedy path extraction did not reach the outbound ', ...
                  'cell (package %d). Increase num_episodes or check the layout.'], numb);
        end
    end

    path = [path; end_point];
    directions = [directions; [-xmo -ymo];];
    
    tc = 0;
    
    % figure;
    % plot(1:num_episodes, total_rewards, 'LineWidth', 2);
    % xlabel('Episode');
    % ylabel('Total Reward');
    % title('Total Reward per Episode for Q-Learning (' + string(numb)+')');
end

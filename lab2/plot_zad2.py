import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

N = [25, 50, 100]
for n in N:
    filename = f"wyniki_zad2/wynik_{n}.txt"

    with open(filename, "r") as f:
        raw_frames = f.read().strip().split('\n\n')

    # Convert text blocks into numpy arrays
    frames = []
    for block in raw_frames:
        # Convert each line in the block to a float
        data = np.array([float(val) for val in block.split('\n') if val.strip() != ''])
        frames.append(data)

    N = len(frames[0])
    x = np.linspace(0, 1, N) # Assuming x_min = 0, x_max = 1

    # 2. Set up the Matplotlib Figure
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.1, 1.2) # Adjusted based on your initial conditions
    ax.set_xlabel("x")
    ax.set_ylabel("c(x, t)")
    ax.set_title("1D Galerkin Method - Implicit Euler")
    ax.grid(True)

    # Create an empty line object that we will update in the animation
    line, = ax.plot([], [], 'b-o', lw=2, markersize=5)

    # 3. Animation Functions
    def init():
        line.set_data([], [])
        return line,

    t_max = 1.0
    dt = t_max / 1000
    time_text = ax.text(0.02, 0.95, '', transform=ax.transAxes)
    
    def update(frame_index):
        # Update the y-data of the line to the current time step
        y = frames[frame_index]
        line.set_data(x, y)
        t = frame_index * dt
        time_text.set_text(f"t = {t:.4f}")
        return line, time_text

    # 4. Generate the Animation
    # frames=len(frames) dictates how many total frames to draw
    # interval=50 means 50 milliseconds per frame (20 FPS)
    ani = FuncAnimation(fig, update, frames=len(frames),
                        init_func=init, blit=True, interval=50)

    # 5. Save as GIF
    output_file = f"wyniki_zad2/symulacja_{n}.gif"
    print(f"Saving animation to {output_file}...")
    ani.save(output_file, writer='pillow', fps=20)
    print("Done!")
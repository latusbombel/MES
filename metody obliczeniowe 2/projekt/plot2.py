import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def plot_wavefunctions():
    try:
        # Wczytujemy zdefiniowane w C++ nagłówki kolumn
        df = pd.read_csv('psi.dat')
    except FileNotFoundError:
        print("Nie znaleziono pliku psi.dat!")
        return

    # Usunięcie powielonych punktów na stykach elementów
    df['x'] = df['x'].round(4)
    df['y'] = df['y'].round(4)
    df = df.groupby(['x', 'y']).mean().reset_index()

    # Tworzenie siatki 2x2 dla 4 stanów
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))
    states = ['psi0', 'psi1', 'psi2', 'psi3']
    titles = ['Stan podstawowy', '1. stan wzbudzony', 
              '2. stan wzbudzony', '3. stan wzbudzony']

    for i, ax in enumerate(axs.flat):
        state = states[i]
        
        # Obliczamy maksymalną amplitudę, aby wyśrodkować kolorystykę na zerze
        abs_max = df[state].abs().max()
        
        # Rysujemy punkty bez interpolacji Delaunaya, żeby uniknąć trapezu
        sc = ax.scatter(df['x'], df['y'], c=df[state], cmap='RdBu_r', 
                        s=15, marker='s', vmin=-abs_max, vmax=abs_max)
        
        ax.set_aspect('equal', adjustable='box')
        ax.set_title(titles[i], fontsize=14)
        ax.set_xlabel('x (nm)')
        ax.set_ylabel('y (nm)')
        
        # Pasek legendy dopasowany do subplotu
        cbar = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label(r'Amplituda $\Psi$')

    plt.suptitle(rf"Funkcje falowe 4 najniższych stanów, V_0=1000", fontsize=18)
    plt.tight_layout(rect=[0, 0, 1, 0.96]) # Margines dla głównego tytułu
    
    plt.savefig('funkcje_falowe_V1000.png', dpi=600)
    print("Zapisano wykresy w pliku funkcje_falowe.svg")
    plt.show()

    fig, axs = plt.subplots(2, 1, figsize=(14, 10))
    tolerancja = 1e-5
    maska_x0 = np.abs(df['x'] - 0.0) < tolerancja
    przekroj_x0 = df[maska_x0].sort_values(by='y')
    if przekroj_x0.empty and not df.empty:
        nearest_x = df.loc[(df['x'] - 0.0).abs().idxmin(), 'x']
        przekroj_x0 = df[np.isclose(df['x'], nearest_x, atol=1e-9)].sort_values(by='y')
        print(f"Brak x = 0; użyto najbliższego przekroju x = {nearest_x}")
    for i, ax in enumerate(axs.flat):
        state = states[i]
        ax.plot(przekroj_x0['y'], przekroj_x0[state], '-k', linewidth=2)
        ax.set_title(titles[i], fontsize=13)
        ax.set_xlabel('y (nm)')
        ax.set_ylabel(rf'$\{state}(0, y)$')
        ax.grid(True)
    plt.suptitle(rf'Przekrój funkcji falowej dla x = 0 nm, V_0=1000')
    plt.savefig('f_fal_x0_v1000.png', dpi=600)

if __name__ == '__main__':
    plot_wavefunctions()
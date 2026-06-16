import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as SciPyRotation
import csv

# --- 1. KINEMATIC MATH FUNCTIONS ---

def normalize(v):
    norm = np.linalg.norm(v)
    return v / norm if norm > 1e-8 else v

def rotation_matrix_from_vectors(vec1, vec2):
    """Calculates the minimal rotation matrix to align vec1 to vec2."""
    a = normalize(np.array(vec1))
    b = normalize(np.array(vec2))
    v = np.cross(a, b)
    c = np.dot(a, b)
    
    if c > 0.999999: return np.eye(3)
    if c < -0.999999: return -np.eye(3) 
    
    s = np.linalg.norm(v)
    kmat = np.array([[0, -v[2], v[1]], 
                     [v[2], 0, -v[0]], 
                     [-v[1], v[0], 0]])
    return np.eye(3) + kmat + kmat.dot(kmat) * ((1 - c) / (s ** 2))

def rotate_point(pt, axis_start, axis_end, theta_rad):
    """Rotates a 3D point around an arbitrary axis segment."""
    axis = normalize(np.array(axis_end) - np.array(axis_start))
    rot_matrix = SciPyRotation.from_rotvec(axis * theta_rad).as_matrix()
    return axis_start + rot_matrix @ (pt - axis_start)

# --- 2. GUI AND SOLVER CLASS ---

class SuspensionSolverGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("3D Double Wishbone Kinematics Solver")
        self.root.geometry("950x650")
        
        # Updated with the coordinates from your screenshot
        self.default_coords = {
            'UCA Fore': [95, 300, 420],
            'UCA Aft': [-105, 300, 420],
            'LCA Fore': [110, 300, 150],
            'LCA Aft': [-100, 300, 150],
            'UBJ': [-5, 469, 420],
            'LBJ': [5, 553, 140],
            'TRI': [55, 280, 550],  # Shortened key to fix the KeyError
            'TRO': [90, 467, 545],  # Shortened key to fix the KeyError
            'WC': [0, 600, 278.5]   # Shortened key to fix the KeyError
        }
        
        self.entries = {}
        self.results_data = [] # To store data for CSV export
        self.build_ui()

    def build_ui(self):
        # Left Panel: Inputs
        input_frame = tk.LabelFrame(self.root, text="Input Coordinates (X, Y, Z in mm)", padx=10, pady=10)
        input_frame.pack(side=tk.LEFT, fill=tk.Y, padx=10, pady=10)
        
        tk.Label(input_frame, text="Point").grid(row=0, column=0, sticky='w')
        tk.Label(input_frame, text="X").grid(row=0, column=1)
        tk.Label(input_frame, text="Y").grid(row=0, column=2)
        tk.Label(input_frame, text="Z").grid(row=0, column=3)
        
        row = 1
        for name, coords in self.default_coords.items():
            tk.Label(input_frame, text=name).grid(row=row, column=0, sticky='w', pady=2)
            xyz_entries = []
            for i, val in enumerate(coords):
                ent = tk.Entry(input_frame, width=8)
                ent.insert(0, str(val))
                ent.grid(row=row, column=1+i, padx=2)
                xyz_entries.append(ent)
            self.entries[name] = xyz_entries
            row += 1
            
        self.run_btn = tk.Button(input_frame, text="Run Simulation", command=self.run_simulation, bg="#4CAF50", fg="white", font=('Arial', 10, 'bold'))
        self.run_btn.grid(row=row, column=0, columnspan=4, pady=(20, 5), sticky="ew")

        # Added CSV Export Button to satisfy assignment requirements
        self.csv_btn = tk.Button(input_frame, text="Export to CSV", command=self.export_csv, bg="#2196F3", fg="white", font=('Arial', 10, 'bold'), state=tk.DISABLED)
        self.csv_btn.grid(row=row+1, column=0, columnspan=4, pady=5, sticky="ew")
        
        self.status_var = tk.StringVar()
        self.status_var.set("Ready.")
        tk.Label(input_frame, textvariable=self.status_var, fg="blue").grid(row=row+2, column=0, columnspan=4, pady=10)

        # Right Panel: Output Table
        output_frame = tk.Frame(self.root)
        output_frame.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=10, pady=10)
        
        columns = ('heave', 'caster', 'camber', 'toe', 'kpi')
        self.tree = ttk.Treeview(output_frame, columns=columns, show='headings')
        self.tree.heading('heave', text='Heave (mm)')
        self.tree.heading('caster', text='Caster (°)')
        self.tree.heading('camber', text='Camber (°)')
        self.tree.heading('toe', text='Toe (°)')
        self.tree.heading('kpi', text='KPI (°)')
        
        self.tree.column('heave', width=80, anchor='center')
        self.tree.column('caster', width=80, anchor='center')
        self.tree.column('camber', width=80, anchor='center')
        self.tree.column('toe', width=80, anchor='center')
        self.tree.column('kpi', width=80, anchor='center')
        
        scrollbar = ttk.Scrollbar(output_frame, orient=tk.VERTICAL, command=self.tree.yview)
        self.tree.configure(yscroll=scrollbar.set)
        scrollbar.pack(side=tk.RIGHT, fill=tk.Y)
        self.tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

    def run_simulation(self):
        self.status_var.set("Solving...")
        self.csv_btn.config(state=tk.DISABLED)
        self.root.update_idletasks()
        self.results_data = [] # Clear previous data
        
        # Clear table
        for item in self.tree.get_children():
            self.tree.delete(item)
            
        # Parse inputs
        try:
            pts = {name: np.array([float(e.get()) for e in entries]) for name, entries in self.entries.items()}
        except ValueError:
            self.status_var.set("Error: Invalid number format.")
            return

        # 1. Setup Initial Rigid Upright Geometry
        v_steer_init = normalize(pts['UBJ'] - pts['LBJ'])
        upright_len = np.linalg.norm(pts['UBJ'] - pts['LBJ'])
        tierod_len = np.linalg.norm(pts['TRO'] - pts['TRI'])
        
        # 2. Objective Function for the Solver
        def objective(angles, target_bump):
            th_u, th_l, th_s = angles
            
            # Rotate arms
            new_ubj = rotate_point(pts['UBJ'], pts['UCA Fore'], pts['UCA Aft'], th_u)
            new_lbj = rotate_point(pts['LBJ'], pts['LCA Fore'], pts['LCA Aft'], th_l)
            
            # Build Upright Rotation Matrix
            v_steer_new = normalize(new_ubj - new_lbj)
            rot_align = rotation_matrix_from_vectors(v_steer_init, v_steer_new)
            rot_twist = SciPyRotation.from_rotvec(v_steer_new * th_s).as_matrix()
            rot_total = rot_twist @ rot_align
            
            # Apply matrix to TRO and Wheel Center
            new_tro = new_lbj + rot_total @ (pts['TRO'] - pts['LBJ'])
            new_wc = new_lbj + rot_total @ (pts['WC'] - pts['LBJ'])
            
            # Penalties
            err_uprt = (np.linalg.norm(new_ubj - new_lbj) - upright_len)**2
            err_tie = (np.linalg.norm(new_tro - pts['TRI']) - tierod_len)**2
            err_z = (new_wc[2] - (pts['WC'][2] + target_bump))**2
            
            return err_uprt + err_tie + err_z

        # 3. Iteration Loop (-25 to 25, 0.5 step)
        heave_range = np.linspace(-25, 25, 101)
        guess = [0.0, 0.0, 0.0] 
        
        for heave in heave_range:
            sol = minimize(objective, guess, args=(heave,), method='Nelder-Mead', tol=1e-6)
            guess = sol.x 
            
            th_u, th_l, th_s = sol.x
            new_ubj = rotate_point(pts['UBJ'], pts['UCA Fore'], pts['UCA Aft'], th_u)
            new_lbj = rotate_point(pts['LBJ'], pts['LCA Fore'], pts['LCA Aft'], th_l)
            
            v_steer_new = normalize(new_ubj - new_lbj)
            rot_total = SciPyRotation.from_rotvec(v_steer_new * th_s).as_matrix() @ rotation_matrix_from_vectors(v_steer_init, v_steer_new)
            
            # Alignment calculations
            caster = np.degrees(np.arctan2(-v_steer_new[0], v_steer_new[2]))
            kpi = np.degrees(np.arctan2(-v_steer_new[1], v_steer_new[2]))
            
            f_new = rot_total @ np.array([1.0, 0.0, 0.0]) 
            s_new = rot_total @ np.array([0.0, 1.0, 0.0]) 
            
            camber = np.degrees(np.arcsin(s_new[2]))
            toe = np.degrees(np.arctan2(-f_new[1], f_new[0]))
            
            row_data = (f"{heave:+.1f}", f"{caster:.3f}", f"{camber:.3f}", f"{toe:.3f}", f"{kpi:.3f}")
            self.results_data.append(row_data)
            
            self.tree.insert('', tk.END, values=row_data)
            
            if int(heave * 2) % 10 == 0:
                self.root.update()

        self.status_var.set("Simulation Complete.")
        self.csv_btn.config(state=tk.NORMAL) # Enable CSV button

    def export_csv(self):
        if not self.results_data:
            return
            
        file_path = filedialog.asksaveasfilename(
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")],
            title="Save Output as CSV"
        )
        
        if file_path:
            try:
                with open(file_path, mode='w', newline='') as file:
                    writer = csv.writer(file)
                    # Write headers
                    writer.writerow(['Heave (mm)', 'Caster (deg)', 'Camber (deg)', 'Toe (deg)', 'KPI (deg)'])
                    # Write data
                    writer.writerows(self.results_data)
                self.status_var.set(f"Saved: {file_path.split('/')[-1]}")
            except Exception as e:
                messagebox.showerror("Error", f"Failed to save file:\n{e}")

if __name__ == "__main__":
    root = tk.Tk()
    app = SuspensionSolverGUI(root)
    root.mainloop()

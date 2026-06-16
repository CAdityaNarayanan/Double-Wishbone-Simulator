# 3D Double Wishbone Suspension Kinematics Solver

A desktop-based engineering application built in Python using **Tkinter**, **SciPy**, and **NumPy**. This utility uses optimization algorithms to solve the three-dimensional multi-link kinematic transformations of a double wishbone suspension system under vertical travel (**Heave**)[cite: 2]. It tracks essential alignment metrics including **Caster**, **Camber**, **Toe**, and **Kingpin Inclination (KPI)**[cite: 2].

## 🛠️ System Architecture & Mathematical Approach

The simulation solves the multi-body constraint framework by treating the control arms as rotational links and the steering knuckle/upright as a rigid body[cite: 2].

1. **Link Rotation Constraints:** Control arms (UCA and LCA) are constrained to pivot around their respective chassis mounting vectors defined by the *Fore* and *Aft* points[cite: 2]. Rodrigues' formula is implemented via `scipy.spatial.transform.Rotation` to compute positional matrices.
2. **Knuckle Constraint Optimization:** The steering knuckle is guided by spatial boundaries where the physical distances between joint points must remain invariant[cite: 2]. A non-linear numerical solver (`Nelder-Mead` simplex algorithm via `scipy.optimize.minimize`) is deployed to iteratively minimize structural coordinate errors down to an optimized tolerance ($\text{tol} = 10^{-6}$).
3. **Kinematics Tracking:** The solver runs a continuous incremental iteration loop over a $-25\text{mm}$ to $+25\text{mm}$ heave envelope with a high-resolution $0.5\text{mm}$ interval step, computing wheel orientation transformations at every discrete plane.

---

## 📊 Monitored Alignment Metrics

* **Heave ($mm$):** Vertical bump/rebound travel step[cite: 2].
* **Caster Angle ($^\circ$):** Longitudinal inclination of the steering axis[cite: 2].
* **Camber Angle ($^\circ$):** Outward or inward tilt of the wheel relative to the vertical axis[cite: 2].
* **Toe Angle ($^\circ$):** Symmetrical alignment angle of the wheel path relative to the vehicle centerline[cite: 2].
* **KPI / Kingpin Inclination ($^\circ$):** Transverse inclination of the steering axis[cite: 2].

---

## 🚀 Features

- **Hardpoint Input Matrix:** Interactive entry field panel populated with standard coordinate configurations ($X, Y, Z$ Cartesian parameters in millimeters).
- **Asynchronous Data Solver:** Computes kinematic transformations dynamically across $101$ physical height data coordinates.
- **Dynamic Data Visualization Table:** Clean, multi-column `Treeview` interface formatting and outputting active calculations in real time.
- **Data Export Pipeline:** Built-in spreadsheet exporter module saving raw outputs into formatted `.csv` sheets for immediate external CAD/MBD post-processing.

---

## 📦 Prerequisites & Installation

Ensure you have Python 3.8+ installed on your operating system.

### 1. Clone the Repository
```bash
git clone [https://github.com/YOUR_USERNAME/Double-Wishbone-Simulator.git](https://github.com/YOUR_USERNAME/Double-Wishbone-Simulator.git)
cd Double-Wishbone-Simulator
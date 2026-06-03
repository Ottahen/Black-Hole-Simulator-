#include <stdio.h>
#include <math.h>

// Gravitational acceleration in proper time: d²r/dτ² = -M / r²
double acceleration(double r, double M) {
    return -M / (r * r);
}

// 4th order Runge-Kutta integrator for the system:
//   dr/dτ = v
//   dv/dτ = a(r)
void rk4_step(double *r, double *v, double dt, double M) {
    double r1 = *r, v1 = *v;
    double a1 = acceleration(r1, M);
    
    double r2 = r1 + 0.5 * dt * v1;
    double v2 = v1 + 0.5 * dt * a1;
    double a2 = acceleration(r2, M);
    
    double r3 = r1 + 0.5 * dt * v2;
    double v3 = v1 + 0.5 * dt * a2;
    double a3 = acceleration(r3, M);
    
    double r4 = r1 + dt * v3;
    double v4 = v1 + dt * a3;
    double a4 = acceleration(r4, M);
    
    // Weighted average
    *r = r1 + dt * (v1 + 2.0*v2 + 2.0*v3 + v4) / 6.0;
    *v = v1 + dt * (a1 + 2.0*a2 + 2.0*a3 + a4) / 6.0;
}

int main() {
    double M = 1.0;           // black hole mass (geometric units)
    double Rs = 2.0 * M;      // Schwarzschild radius
    
    double r = 10.0;          // initial radial coordinate (outside horizon)
    double v = 0.0;           // initial radial velocity (start from rest)
    double tau = 0.0;         // proper time experienced by the infalling particle
    
    double dt = 0.001;        // proper time step (small for accuracy)
    double next_print = 0.0;  // for output every Δτ = 0.1
    double print_interval = 0.1;
    
    printf("# Schwarzschild black hole radial infall simulation\n");
    printf("# M = %.1f (geometric units, G=c=1), Rs = %.2f\n", M, Rs);
    printf("# Initial r = %.2f, v = %.2f (c = 1)\n", r, v);
    printf("#\n");
    printf("# %10s %12s %12s %15s\n", "τ (M)", "r (M)", "v (c)", "status");
    printf("# ------------------------------------------------------\n");
    
    while (r > Rs) {
        // Take one integration step
        rk4_step(&r, &v, dt, M);
        tau += dt;
        
        // Output at regular intervals
        if (tau >= next_print) {
            printf("%12.6f %12.6f %12.6f\n", tau, r, v);
            next_print += print_interval;
        }
        
        // Safety: prevent falling below r = 0 (unphysical)
        if (r <= 0.0) break;
    }
    
    // Final crossing event
    printf("%12.6f %12.6f %12.6f  <<< ENTERED BLACK HOLE\n", tau, r, v);
    printf("\nProper time from r=%.2f to event horizon: %.6f M\n", 
           10.0, tau);
    printf("(For M = 10 solar masses, multiply by 4.93e-5 s to get seconds)\n");
    
    return 0;
}
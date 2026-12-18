package gw

import (
	"math"
	"math/cmplx"
	"testing"
)

func TestDFT(t *testing.T) {
	for _, n := range []int{8, 12, 37} {
		x := make([]complex128, n)
		for i := range x {
			x[i] = complex(math.Sin(float64(i)*0.7), math.Cos(float64(i*i)*0.1))
		}
		f := dft(x, -1)
		for k := 0; k < n; k++ {
			var s complex128
			for j := 0; j < n; j++ {
				s += x[j] * cmplx.Exp(complex(0, -2*math.Pi*float64(j*k)/float64(n)))
			}
			if cmplx.Abs(s-f[k]) > 1e-10 {
				t.Fatalf("n=%d k=%d: %v != %v", n, k, f[k], s)
			}
		}
	}
}

// TestFFICircular: a circular binary, r·h_2±2 = A e^{∓2iΩt}: FFI gives h
// back from ψ = ḧ, and dE/dt = Ω dJ_z/dt > 0 with dE/dt = 2(2ΩA)²/16π.
func TestFFICircular(t *testing.T) {
	const A, Om, dt = 0.3, 0.05, 0.5
	n := int(math.Round(10 * math.Pi / Om / dt)) // 5 orbits
	modes := []Mode{{2, -2}, {2, 2}}
	var psi [2][]complex128
	for i := 0; i < n; i++ {
		ti := float64(i) * dt
		h := A * cmplx.Exp(complex(0, -2*Om*ti))
		psi[1] = append(psi[1], complex(-4*Om*Om, 0)*h)
		psi[0] = append(psi[0], complex(-4*Om*Om, 0)*cmplx.Conj(h))
	}
	var news, strain [2][]complex128
	for k := range psi {
		news[k], strain[k] = FFI(psi[k], dt, Om)
	}
	i := n / 2
	h := A * cmplx.Exp(complex(0, -2*Om*float64(i)*dt))
	if cmplx.Abs(strain[1][i]-h) > 1e-3*A {
		t.Errorf("strain %v, want %v", strain[1][i], h)
	}
	dE, dJ, dP := Fluxes(modes, []complex128{news[0][i], news[1][i]}, []complex128{strain[0][i], strain[1][i]})
	want := 2 * (2 * Om * A) * (2 * Om * A) / (16 * math.Pi)
	t.Logf("dE/dt %.6e (want %.6e), dJz/dt %.6e, dE/dJ %.5f, dP %v", dE, want, dJ, dE/dJ, dP)
	if math.Abs(dE-want) > 1e-3*want || math.Abs(dE/dJ-Om) > 1e-3*Om {
		t.Errorf("fluxes wrong")
	}
	if math.Abs(dP[0])+math.Abs(dP[1])+math.Abs(dP[2]) > 2e-3*dE {
		t.Errorf("equal-mass circular binary radiates momentum %v", dP)
	}
}

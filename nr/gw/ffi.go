package gw

import (
	"math"
	"math/cmplx"
)

// FFI integrates a uniformly sampled signal twice in time by
// fixed-frequency integration (Reisswig & Pollney 2011): in Fourier space
// a time integral is a division by iω, with |ω| replaced by ω0 below the
// cutoff ω0 (this suppresses the drift that the integration constants and
// noise cause at low frequencies). It returns ∫ψ dt and ∫∫ψ dt².
func FFI(psi []complex128, dt, omega0 float64) (news, strain []complex128) {
	n := len(psi)
	f := dft(psi, -1)
	fn := make([]complex128, n)
	fh := make([]complex128, n)
	for k := 0; k < n; k++ {
		kk := k
		if k > n/2 {
			kk = k - n
		}
		w := 2 * math.Pi * float64(kk) / (float64(n) * dt)
		if math.Abs(w) < omega0 {
			if w < 0 {
				w = -omega0
			} else {
				w = omega0
			}
		}
		// d/dt ↔ iω for the transform Σ x e^{−iωt}
		fn[k] = f[k] / complex(0, w)
		fh[k] = fn[k] / complex(0, w)
	}
	news, strain = dft(fn, 1), dft(fh, 1)
	for i := range news {
		news[i] /= complex(float64(n), 0)
		strain[i] /= complex(float64(n), 0)
	}
	return news, strain
}

// dft: discrete Fourier transform with the sign of the exponent (any n).
func dft(x []complex128, sign float64) []complex128 {
	n := len(x)
	if n&(n-1) == 0 {
		return fft2(x, sign)
	}
	return bluestein(x, sign)
}

// fft2: radix-2 FFT (n a power of 2).
func fft2(x []complex128, sign float64) []complex128 {
	n := len(x)
	a := append([]complex128(nil), x...)
	for i, j := 1, 0; i < n; i++ {
		bit := n >> 1
		for ; j&bit != 0; bit >>= 1 {
			j ^= bit
		}
		j ^= bit
		if i < j {
			a[i], a[j] = a[j], a[i]
		}
	}
	for size := 2; size <= n; size <<= 1 {
		w := cmplx.Exp(complex(0, sign*2*math.Pi/float64(size)))
		for st := 0; st < n; st += size {
			wk := complex(1, 0)
			for k := 0; k < size/2; k++ {
				u, v := a[st+k], a[st+k+size/2]*wk
				a[st+k], a[st+k+size/2] = u+v, u-v
				wk *= w
			}
		}
	}
	return a
}

// bluestein: DFT of any length via a convolution of power-of-2 length.
func bluestein(x []complex128, sign float64) []complex128 {
	n := len(x)
	m := 1
	for m < 2*n-1 {
		m <<= 1
	}
	chirp := make([]complex128, n)
	for k := 0; k < n; k++ {
		kk := float64((k * k) % (2 * n)) // exact phase for large k
		chirp[k] = cmplx.Exp(complex(0, sign*math.Pi*kk/float64(n)))
	}
	a := make([]complex128, m)
	b := make([]complex128, m)
	for k := 0; k < n; k++ {
		a[k] = x[k] * chirp[k]
	}
	b[0] = cmplx.Conj(chirp[0])
	for k := 1; k < n; k++ {
		b[k] = cmplx.Conj(chirp[k])
		b[m-k] = b[k]
	}
	fa, fb := fft2(a, -1), fft2(b, -1)
	for i := range fa {
		fa[i] *= fb[i]
	}
	c := fft2(fa, 1)
	out := make([]complex128, n)
	for k := 0; k < n; k++ {
		out[k] = c[k] / complex(float64(m), 0) * chirp[k]
	}
	return out
}

// Fluxes are the radiated energy, angular momentum (z) and linear momentum
// per time, from news N_lm = ∫r·ψ_lm dt and strain r·h_lm of all modes
// l = 2..lmax (Ruiz et al. 2008, eqs. 3.8, 3.22, 3.14, 3.15). The recoil
// of the source is −P.
func Fluxes(modes []Mode, news, strain []complex128) (dE, dJz float64, dP [3]float64) {
	idx := map[Mode]int{}
	for i, m := range modes {
		idx[m] = i
	}
	get := func(f []complex128, l, m int) complex128 {
		if i, ok := idx[Mode{l, m}]; ok {
			return f[i]
		}
		return 0
	}
	alm := func(l, m int) float64 {
		return math.Sqrt(float64((l-m)*(l+m+1))) / float64(l*(l+1))
	}
	blm := func(l, m int) float64 {
		if l < 2 {
			return 0
		}
		v := float64((l-2)*(l+2)*(l+m)*(l+m-1)) / float64((2*l-1)*(2*l+1))
		if v <= 0 {
			return 0
		}
		return math.Sqrt(v) / float64(2*l)
	}
	clm := func(l, m int) float64 { return 2 * float64(m) / float64(l*(l+1)) }
	dlm := func(l, m int) float64 {
		v := float64((l-2)*(l+2)*(l-m)*(l+m)) / float64((2*l-1)*(2*l+1))
		if v <= 0 {
			return 0
		}
		return math.Sqrt(v) / float64(l)
	}
	var pp complex128
	var pz float64
	for i, md := range modes {
		l, m := md.L, md.M
		N := news[i]
		dE += real(N * cmplx.Conj(N))
		dJz += float64(m) * imag(strain[i]*cmplx.Conj(N))
		pp += N * (complex(alm(l, m), 0)*cmplx.Conj(get(news, l, m+1)) +
			complex(blm(l, -m), 0)*cmplx.Conj(get(news, l-1, m+1)) -
			complex(blm(l+1, m+1), 0)*cmplx.Conj(get(news, l+1, m+1)))
		pz += real(N * (complex(clm(l, m), 0)*cmplx.Conj(N) +
			complex(dlm(l, m), 0)*cmplx.Conj(get(news, l-1, m)) +
			complex(dlm(l+1, m), 0)*cmplx.Conj(get(news, l+1, m))))
	}
	dE /= 16 * math.Pi
	dJz /= 16 * math.Pi
	dP = [3]float64{real(pp) / (8 * math.Pi), imag(pp) / (8 * math.Pi), pz / (16 * math.Pi)}
	return
}

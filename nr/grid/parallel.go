package grid

import (
	"runtime"
	"sync"
	"sync/atomic"
)

// nWorkers is the number of goroutines used for grid loops.
var nWorkers = runtime.GOMAXPROCS(0)

// SetWorkers sets the number of worker goroutines (<=0: all CPUs).
func SetWorkers(n int) {
	if n <= 0 {
		n = runtime.GOMAXPROCS(0)
	}
	nWorkers = n
}

// Workers returns the number of worker goroutines.
func Workers() int { return nWorkers }

// ParallelFor splits [0,n) into chunks which are handed out dynamically to
// the workers (dynamic scheduling balances performance and efficiency
// cores). f receives the worker id and a half-open range.
func ParallelFor(n, chunk int, f func(w, lo, hi int)) {
	if n <= 0 {
		return
	}
	nw := nWorkers
	if chunk <= 0 {
		chunk = n / (8 * nw)
		if chunk < 1 {
			chunk = 1
		}
	}
	if nw == 1 || n <= chunk {
		f(0, 0, n)
		return
	}
	if maxw := (n + chunk - 1) / chunk; nw > maxw {
		nw = maxw
	}
	var next int64
	var wg sync.WaitGroup
	wg.Add(nw)
	for w := 0; w < nw; w++ {
		go func(w int) {
			defer wg.Done()
			for {
				hi := int(atomic.AddInt64(&next, int64(chunk)))
				lo := hi - chunk
				if lo >= n {
					return
				}
				if hi > n {
					hi = n
				}
				f(w, lo, hi)
			}
		}(w)
	}
	wg.Wait()
}

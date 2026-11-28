package main

import (
	"bufio"
	"encoding/json"
	"fmt"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
)

var (
	_ = bufio.NewScanner
	_ = json.Marshal
	_ = math.Max
	_ = sort.Strings
	_ = strconv.Itoa
)

type Fasta struct {
	ID  string `json:"id"`
	Seq string `json:"sequence"`
}

func readFasta(path string) ([]Fasta, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []Fasta
	var current *Fasta
	scanner := bufio.NewScanner(f)
	for scanner.Scan() {
		line := strings.TrimSpace(scanner.Text())
		if strings.HasPrefix(line, ">") {
			out = append(out, Fasta{ID: strings.TrimSpace(line[1:])})
			current = &out[len(out)-1]
			continue
		}
		if current != nil && line != "" {
			current.Seq += strings.ToUpper(line)
		}
	}
	return out, scanner.Err()
}

func firstSeq(path string) (Fasta, error) {
	items, err := readFasta(path)
	if err != nil {
		return Fasta{}, err
	}
	if len(items) == 0 {
		return Fasta{}, fmt.Errorf("no sequences in %s", path)
	}
	return items[0], nil
}

func emit(v any) {
	b, _ := json.MarshalIndent(v, "", "  ")
	fmt.Println(string(b))
}

func die(err error) {
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func usage(tool string) {
	fmt.Printf("usage: %s <input.fasta>\n", tool)
	os.Exit(2)
}

type Alignment struct {
	Score float64 `json:"score"`
	A     string  `json:"aligned_a"`
	B     string  `json:"aligned_b"`
}

func globalAlign(a, b string, match, mismatch, gap float64) Alignment {
	n, m := len(a), len(b)
	dp := make([][]float64, n+1)
	for i := range dp {
		dp[i] = make([]float64, m+1)
		dp[i][0] = float64(i) * gap
	}
	for j := 0; j <= m; j++ {
		dp[0][j] = float64(j) * gap
	}
	for i := 1; i <= n; i++ {
		for j := 1; j <= m; j++ {
			sub := mismatch
			if a[i-1] == b[j-1] {
				sub = match
			}
			dp[i][j] = math.Max(dp[i-1][j-1]+sub, math.Max(dp[i-1][j]+gap, dp[i][j-1]+gap))
		}
	}
	i, j := n, m
	var x, y []byte
	for i > 0 || j > 0 {
		if i > 0 && j > 0 {
			sub := mismatch
			if a[i-1] == b[j-1] {
				sub = match
			}
			if dp[i][j] == dp[i-1][j-1]+sub {
				x = append(x, a[i-1]); y = append(y, b[j-1]); i--; j--
				continue
			}
		}
		if i > 0 && dp[i][j] == dp[i-1][j]+gap {
			x = append(x, a[i-1]); y = append(y, '-'); i--
		} else {
			x = append(x, '-'); y = append(y, b[j-1]); j--
		}
	}
	reverseBytes(x); reverseBytes(y)
	return Alignment{dp[n][m], string(x), string(y)}
}

func reverseBytes(b []byte) {
	for i, j := 0, len(b)-1; i < j; i, j = i+1, j-1 {
		b[i], b[j] = b[j], b[i]
	}
}

func main() {
	if len(os.Args) < 3 {
		fmt.Println("usage: needleman-wunsch <a.fasta> <b.fasta> [match mismatch gap]")
		os.Exit(2)
	}
	a, err := firstSeq(os.Args[1]); die(err)
	b, err := firstSeq(os.Args[2]); die(err)
	match, mismatch, gap := 2.0, -1.0, -2.0
	if len(os.Args) > 5 {
		match, err = strconv.ParseFloat(os.Args[3], 64); die(err)
		mismatch, err = strconv.ParseFloat(os.Args[4], 64); die(err)
		gap, err = strconv.ParseFloat(os.Args[5], 64); die(err)
	}
	emit(globalAlign(a.Seq, b.Seq, match, mismatch, gap))
}

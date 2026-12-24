P=../venv/bin/python
(for a in "300 120 1"; do taskset -c 0 $P sample.py $a > s1.log 2>&1; done) &
(for a in "350 120 2"; do taskset -c 1 $P sample.py $a > s2.log 2>&1; done) &
(for n in 1 2 4 6 8 10; do taskset -c 2 $P steps.py 300 lone 5 $n 80 3 >> steps.log 2>>err.log; done) &
(for n in 1 2 4 6 8 10; do taskset -c 3 $P steps.py 350 lone 5 $n 80 4 >> steps.log 2>>err.log; done) &
wait

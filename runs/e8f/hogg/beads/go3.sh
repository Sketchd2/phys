P=../venv/bin/python
(for n in 8 6 10 12; do taskset -c 0 $P steps.py 300 lone 1 $n 200 5 >> steps2.log 2>>err.log; done) &
(for n in 8 6 10 12; do taskset -c 1 $P steps.py 350 lone 1 $n 200 6 >> steps2.log 2>>err.log; done) &
wait

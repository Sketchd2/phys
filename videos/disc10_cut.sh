# The review copy of the disc 10 film, under the 32 MB the page takes. From the folder with the data, with videos/disc10*.py,
# closeup.py and sound_disc10.py beside it. About an hour on four cores. If it is stopped, run it again: finished pieces are kept,
# so remove film-silent.mp4.*.mp4 first when the pictures have changed.
#     sh disc10_cut.sh OUT.mp4
( nice python3 sound_disc10.py . sound.wav & nice python3 disc10_film.py . film-silent.mp4; wait )
ls -l sound.wav film-silent.mp4; A="-c:v libx264 -preset medium -b:v 345k -maxrate 1600k -bufsize 3200k"
ffmpeg -v error -y -i film-silent.mp4 $A -pass 1 -passlogfile pass -an -f null - && ffmpeg -v error -y -i film-silent.mp4 -i sound.wav $A -pass 2 -passlogfile pass -pix_fmt yuv420p -af loudnorm=I=-18:TP=-2 -ar 48000 -c:a aac -b:a 80k -shortest -movflags +faststart $1
ls -l $1; ffprobe -v error -show_entries stream=codec_type,duration -of csv=p=0 $1
ffmpeg -v error -y -i $1 -vf "fps=1/12.2,scale=480:-1,tile=8x6" -frames:v 1 sheet.png; ffmpeg -nostats -i $1 -af ebur128 -f null - 2>&1 | tail -12 | grep "I:\|LRA:"

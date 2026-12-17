/* ---------------------------------------------------------------
   Live quizzes: settings shared by the voting page (poll/index.html)
   and the slides (assets/poll.html).

   `firebase` is the web config of the Firebase project that stores the
   votes. It is not a secret: it only identifies the project, and the
   database rules (firebase/database.rules.json) protect the data.
   While `apiKey` is empty, live voting is off and the slides behave
   like ordinary slides.
----------------------------------------------------------------*/
window.POLL_CONFIG = {
  firebase: {
    apiKey: "AIzaSyAfPYWPbynBo9iOlpFNQBrjHH3CpZzxV0I",
    authDomain: "animtrack-polls.firebaseapp.com",
    databaseURL: "https://animtrack-polls-default-rtdb.europe-west1.firebasedatabase.app",
    projectId: "animtrack-polls",
    appId: "1:88651709238:web:53ac68e94c810c539e5197"
  },
  // Where students vote: the QR codes on the slides point here.
  voteUrl: "https://giulianocolosimo.github.io/animtrack-2627/poll/",
  // Firebase JavaScript SDK, loaded from Google's CDN.
  sdk: "https://www.gstatic.com/firebasejs/12.0.0/"
};
